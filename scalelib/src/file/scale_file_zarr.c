/*
 * Zarr v3 stores for the SCALE file layer.
 *
 * A file created by file_create_zarr_c is one store, <name>.zarr, shared by the processes of a
 * communicator. As for a shared NetCDF file, every process makes the same definition calls, so
 * every process holds all the metadata, and process 0 writes the metadata documents (zarr.json).
 * Data are written with global start and count (the "aggregate" path of the history).
 *
 * Chunks have one record along a time dimension and, along the other dimensions, the length
 * registered by file_zarr_set_chunk_c (the whole length if none is registered). With the subdomain
 * of a process as the chunk, every process writes the files of its own chunks and no data move
 * between processes. A write that covers only parts of chunks is accepted for arrays without a time
 * dimension (axes and coordinates): it is sent to process 0 at the first flush and at the close,
 * and process 0 writes those chunks. For an array with a time dimension it is an error.
 *
 * Shards: every array is sharded (sharding_indexed, index with crc32c at the end).
 * A shard groups chunks of one process: time_shard records (option "zarr:time_shard", default 1)
 * along a time dimension, and the length registered by file_zarr_set_shard_c along other
 * dimensions (default: one chunk). Chunks of a shard not yet complete are kept by the writer and
 * written with the shard at every flush (a later chunk of the shard rereads the file).
 *
 * Codecs of the chunks: bytes (little endian) and blosc (zstd, level 2, byte shuffle).
 * The attributes follow netCDF (long_name, units, _FillValue, missing_value, ...), with
 * _FillValue of floating-point arrays written as xarray writes it for Zarr v3 (base64 of the
 * little-endian float64), so that xarray masks the missing values as for the NetCDF files.
 * Chunk files are written under a temporary name and renamed; with the option "zarr:async=1" the
 * compression and the writes are made by the output worker of scale_file_netcdf.c.
 */
#define _GNU_SOURCE
#include <errno.h>
#include <ftw.h>
#include <stdarg.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include "scale_file_zarr.h"
#ifdef SCALE_ZARR
#include <blosc.h>
#endif

#define ZMAX_DIMS    256
#define ZMAX_ARRAYS 4096
#define ZMAX_TDIMS    16
#define ZMAX_CHUNKS   64
#define ZTCHUNK     1024   /* records per chunk of the time coordinates */
#define ZPATH (File_HLONG + 16*(File_HSHORT+2))
#define TEPS_ZARR 1e-6   /* as TEPS of scale_file_netcdf.c */

#define NC_FILL_FLOAT_  (9.9692099683868690e+36f)  /* netCDF default fill values (axes, coordinates) */
#define NC_FILL_DOUBLE_ (9.9692099683868690e+36)
#define NC_FILL_INT_    (-2147483647)

typedef struct zattr {
  char key[File_HMID+1];
  char *json;              /* value as JSON text */
  struct zattr *next;
} zattr_t;

typedef struct {
  char name[File_HSHORT+1];
  size_t len;              /* the current length of a growing dimension, as far as this process wrote */
  int tdim;                /* a time dimension: its index in tdims; otherwise -1 */
  int grow;                /* grows with the writes (file_zarr_def_dim_c with length 0) */
} zdim_t;

typedef struct {
  char name[File_HSHORT+1];
  double tint;
  long count;              /* index of the last record; -1 before the first */
  double t;                /* end time of the last record */
  double *tend, *tstart;   /* time and the start of its interval for each record */
  size_t cap;
  int dim;                 /* index in dims */
  int arr_time, arr_bnds;  /* coordinate arrays <name> and <name>_bnds */
  long written;            /* records of the coordinates written by process 0 */
} ztdim_t;

typedef struct {
  char name[File_HSHORT+1];
  int dtype;
  int ndims;               /* C order; a time dimension is the first */
  int dim[RANK_MAX];
  size_t chunk[RANK_MAX];  /* inner chunk */
  size_t shard[RANK_MAX];  /* shard (a multiple of the chunk) */
  struct zpend *pend;      /* shards of this process not complete (used only by the writer thread) */
  int tdim;                /* index in tdims, or -1 */
  double fill;
  zattr_t *attrs;
  int dirty;               /* metadata changed since process 0 wrote it */
  size_t meta_shape[RANK_MAX]; /* shape in the metadata last written */
} zarray_t;

typedef struct zpend {    /* compressed chunks of one shard */
  size_t ks[RANK_MAX];     /* shard index */
  size_t n, nfill;         /* chunks per shard, chunks present */
  unsigned char **data;
  size_t *len;
  struct zpend *next;
} zpend_t;

typedef struct zstage {
  int array, ndims;
  size_t start[RANK_MAX], count[RANK_MAX];
  size_t nbytes;
  void *data;              /* stored type, C order */
  struct zstage *next;
} zstage_t;

struct zfile {
  char path[File_HLONG+8];
  MPI_Comm comm;
  int rank, size;
  zdim_t dims[ZMAX_DIMS];
  int ndims;
  zarray_t *arrays[ZMAX_ARRAYS];
  int narrays;
  ztdim_t tdims[ZMAX_TDIMS];
  int ntdims;
  zattr_t *gattrs;
  int gdirty;
  char time_units[File_HMID+1];
  char calendar[File_HSHORT+1];
  int async, clevel;
  int time_shard;          /* records per shard along a time dimension (option "time_shard", default 1) */
  int time_bounds;         /* time coordinates with <time>_bnds (option "time_bounds", default 1) */
  int nflush;
  zstage_t *stage, *stage_tail;
};

/* chunk and shard lengths along named dimensions (file_zarr_set_chunk_c, file_zarr_set_shard_c);
   shard 0: one chunk */
static struct { char name[File_HSHORT+1]; size_t len, shard; } zchunks[ZMAX_CHUNKS];
static int nzchunks = 0;

static int zchunk_entry( const char *dim_name )
{
  int i;
  if ( strlen(dim_name) > File_HSHORT ) return -1;
  for (i=0; i<nzchunks; i++) if ( strcmp(zchunks[i].name, dim_name) == 0 ) return i;
  if ( nzchunks >= ZMAX_CHUNKS ) return -1;
  strcpy(zchunks[nzchunks].name, dim_name);
  zchunks[nzchunks].len = 0;
  zchunks[nzchunks].shard = 0;
  return nzchunks++;
}

int file_zarr_set_chunk_c( const char *dim_name, // (in)
                           const int   len )     // (in)
{
  int i = zchunk_entry(dim_name);
  if ( len < 1 || i < 0 ) return ERROR_CODE;
  zchunks[i].len = len;
  return SUCCESS_CODE;
}

int file_zarr_set_shard_c( const char *dim_name, // (in)
                           const int   len )     // (in) a multiple of the chunk length; 0: one chunk
{
  int i = zchunk_entry(dim_name);
  if ( len < 0 || i < 0 ) return ERROR_CODE;
  zchunks[i].shard = len;
  return SUCCESS_CODE;
}

/* ------------------------------------------------------------------ helpers */

static size_t esize( const int dtype )
{
  switch ( dtype ) {
  case File_REAL4:    return 4;
  case File_REAL8:    return 8;
  case File_INTEGER2: return 2;
  case File_INTEGER4: return 4;
  case File_INTEGER8: return 8;
  case File_INTEGER1: return 1;
  }
  return 0;
}

static const char *dtype_name( const int dtype )
{
  switch ( dtype ) {
  case File_REAL4:    return "float32";
  case File_REAL8:    return "float64";
  case File_INTEGER2: return "int16";
  case File_INTEGER4: return "int32";
  case File_INTEGER8: return "int64";
  case File_INTEGER1: return "int8";
  }
  return NULL;
}

/* n elements of src (sprec 8: double, 4: float, 0: already of dtype) to dst of dtype */
static void put_elems( void *dst, const int dtype, const void *src, const int sprec, const size_t n )
{
  size_t i;
  if ( sprec == 0 || ( sprec == 8 && dtype == File_REAL8 ) || ( sprec == 4 && dtype == File_REAL4 ) ) {
    memcpy(dst, src, n*esize(dtype));
    return;
  }
#define CONVERT(ST, DT) { const ST *s = (const ST*)src; DT *d = (DT*)dst; for (i=0; i<n; i++) d[i] = (DT)s[i]; }
  if ( sprec == 8 ) {
    switch ( dtype ) {
    case File_REAL4:    CONVERT(double, float);   break;
    case File_INTEGER2: CONVERT(double, int16_t); break;
    case File_INTEGER4: CONVERT(double, int32_t); break;
    case File_INTEGER8: CONVERT(double, int64_t); break;
    case File_INTEGER1: CONVERT(double, int8_t);  break;
    }
  } else {
    switch ( dtype ) {
    case File_REAL8:    CONVERT(float, double);  break;
    case File_INTEGER2: CONVERT(float, int16_t); break;
    case File_INTEGER4: CONVERT(float, int32_t); break;
    case File_INTEGER8: CONVERT(float, int64_t); break;
    case File_INTEGER1: CONVERT(float, int8_t);  break;
    }
  }
#undef CONVERT
}

static void fill_elems( void *dst, const int dtype, const double fill, const size_t n )
{
  size_t i;
  switch ( dtype ) {
  case File_REAL4:    { float   *d = dst; for (i=0; i<n; i++) d[i] = (float)fill;   } break;
  case File_REAL8:    { double  *d = dst; for (i=0; i<n; i++) d[i] = fill;          } break;
  case File_INTEGER2: { int16_t *d = dst; for (i=0; i<n; i++) d[i] = (int16_t)fill; } break;
  case File_INTEGER4: { int32_t *d = dst; for (i=0; i<n; i++) d[i] = (int32_t)fill; } break;
  case File_INTEGER8: { int64_t *d = dst; for (i=0; i<n; i++) d[i] = (int64_t)fill; } break;
  case File_INTEGER1: { int8_t  *d = dst; for (i=0; i<n; i++) d[i] = (int8_t)fill;  } break;
  }
}

/* copy the box lo..hi (global indices) from the block src (origin so, shape ss, sprec as in
   put_elems) into the block dst (origin dor, shape ds, type dtype) */
static void copy_box( void *dst, const size_t *dor, const size_t *ds,
                      const void *src, const size_t *so, const size_t *ss, const int sprec,
                      const size_t *lo, const size_t *hi, const int nd, const int dtype )
{
  size_t es = esize(dtype), ses = sprec ? (size_t)sprec : es;
  size_t idx[RANK_MAX], run;
  int d;
  if ( nd == 0 ) {
    put_elems(dst, dtype, src, sprec, 1);
    return;
  }
  for (d=0; d<nd; d++) {
    if ( hi[d] <= lo[d] ) return;
    idx[d] = lo[d];
  }
  run = hi[nd-1] - lo[nd-1];
  for (;;) {
    size_t doff = 0, soff = 0;
    for (d=0; d<nd; d++) {
      doff = doff * ds[d] + ( idx[d] - dor[d] );
      soff = soff * ss[d] + ( idx[d] - so[d] );
    }
    put_elems((char*)dst + doff*es, dtype, (const char*)src + soff*ses, sprec, run);
    for (d=nd-2; d>=0; d--) {
      if ( ++idx[d] < hi[d] ) break;
      idx[d] = lo[d];
    }
    if ( d < 0 ) break;
  }
}

/* growing string for JSON documents */
typedef struct { char *s; size_t n, cap; } sbuf_t;

static void sb_add( sbuf_t *b, const char *fmt, ... )
{
  va_list ap;
  int m;
  for (;;) {
    size_t room = b->cap - b->n;
    va_start(ap, fmt);
    m = vsnprintf(b->s ? b->s + b->n : NULL, b->s ? room : 0, fmt, ap);
    va_end(ap);
    if ( b->s && (size_t)m < room ) { b->n += m; return; }
    b->cap = ( b->cap + m + 1 ) * 2;
    b->s = realloc(b->s, b->cap);
  }
}

static void sb_str( sbuf_t *b, const char *str )
{
  const unsigned char *p;
  sb_add(b, "\"");
  for (p=(const unsigned char*)str; *p; p++) {
    switch ( *p ) {
    case '"':  sb_add(b, "\\\""); break;
    case '\\': sb_add(b, "\\\\"); break;
    case '\n': sb_add(b, "\\n");  break;
    case '\t': sb_add(b, "\\t");  break;
    case '\r': sb_add(b, "\\r");  break;
    default:
      if ( *p < 0x20 ) sb_add(b, "\\u%04x", *p);
      else             sb_add(b, "%c", *p);
    }
  }
  sb_add(b, "\"");
}

static void sb_real( sbuf_t *b, const double v, const int single )
{
  (void)single;
  if ( isnan(v) )      sb_add(b, "\"NaN\"");
  else if ( isinf(v) ) sb_add(b, v > 0 ? "\"Infinity\"" : "\"-Infinity\"");
  else                 sb_add(b, "%.17g", v);  /* a float32 value exactly, also when read as float64 */
}

/* xarray's _FillValue for floating-point Zarr v3 arrays: base64 of the little-endian float64 */
static void sb_fill_b64( sbuf_t *b, const double v )
{
  static const char tab[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  unsigned char in[9];
  char out[13];
  int i, o = 0;
  memcpy(in, &v, 8);  /* little endian (aarch64, x86-64) */
  in[8] = 0;
  for (i=0; i<9; i+=3) {
    unsigned v3 = ( in[i] << 16 ) | ( in[i+1] << 8 ) | in[i+2];
    out[o++] = tab[(v3>>18) & 63];
    out[o++] = tab[(v3>>12) & 63];
    out[o++] = tab[(v3>> 6) & 63];
    out[o++] = tab[ v3      & 63];
  }
  out[11] = '=';  /* 8 bytes: the last group has two bytes */
  out[12] = '\0';
  sb_add(b, "\"%s\"", out);
}

static char *json_text( const char *v )
{
  sbuf_t b = {0};
  sb_str(&b, v);
  return b.s;
}

static char *json_values( const int type, const void *v, const int len )
{
  sbuf_t b = {0};
  int i;
  if ( len != 1 ) sb_add(&b, "[");
  for (i=0; i<len; i++) {
    if ( i > 0 ) sb_add(&b, ", ");
    switch ( type ) {
    case File_INTEGER4: sb_add(&b, "%d", ((const int*)v)[i]); break;
    case File_REAL4:    sb_real(&b, ((const float*)v)[i], 1); break;
    case File_REAL8:    sb_real(&b, ((const double*)v)[i], 0); break;
    }
  }
  if ( len != 1 ) sb_add(&b, "]");
  if ( b.s == NULL ) sb_add(&b, "[]");
  return b.s;
}

/* set (or replace) an attribute; takes json */
static void set_attr( zattr_t **list, const char *key, char *json )
{
  zattr_t *a, *last = NULL;
  for (a=*list; a; a=a->next) {
    if ( strcmp(a->key, key) == 0 ) {
      free(a->json);
      a->json = json;
      return;
    }
    last = a;
  }
  a = (zattr_t*) calloc(1, sizeof(zattr_t));
  strncpy(a->key, key, File_HMID);
  a->json = json;
  if ( last ) last->next = a; else *list = a;
}

static void free_attrs( zattr_t *a )
{
  while ( a ) {
    zattr_t *n = a->next;
    free(a->json);
    free(a);
    a = n;
  }
}

static int find_dim( const zfile_t *z, const char *name )
{
  int i;
  for (i=0; i<z->ndims; i++) if ( strcmp(z->dims[i].name, name) == 0 ) return i;
  return -1;
}

static int find_array( const zfile_t *z, const char *name )
{
  int i;
  for (i=0; i<z->narrays; i++) if ( strcmp(z->arrays[i]->name, name) == 0 ) return i;
  return -1;
}

static int new_dim( zfile_t *z, const char *name, const size_t len, const int tdim )
{
  if ( z->ndims >= ZMAX_DIMS || strlen(name) > File_HSHORT ) {
    fprintf(stderr, "Error: zarr: cannot define dimension %s\n", name);
    return -1;
  }
  strcpy(z->dims[z->ndims].name, name);
  z->dims[z->ndims].len = len;
  z->dims[z->ndims].tdim = tdim;
  z->dims[z->ndims].grow = 0;
  return z->ndims++;
}

static size_t dim_len( const zfile_t *z, const int d )
{
  const zdim_t *dm = &z->dims[d];
  if ( dm->tdim >= 0 ) return (size_t)( z->tdims[dm->tdim].count + 1 );
  return dm->len;
}

/* new array; tchunk: chunk length along a time dimension */
static int new_array( zfile_t *z, const char *name, const int dtype, const int ndims, const int *dim,
                      const double fill, const size_t tchunk )
{
  zarray_t *a;
  int d, i;
  if ( z->narrays >= ZMAX_ARRAYS || strlen(name) > File_HSHORT || esize(dtype) == 0 || ndims > RANK_MAX ) {
    fprintf(stderr, "Error: zarr: cannot define array %s\n", name);
    return -1;
  }
  a = (zarray_t*) calloc(1, sizeof(zarray_t));
  strcpy(a->name, name);
  a->dtype = dtype;
  a->ndims = ndims;
  a->tdim = -1;
  a->fill = fill;
  a->dirty = 1;
  for (d=0; d<ndims; d++) {
    const zdim_t *dm = &z->dims[dim[d]];
    a->dim[d] = dim[d];
    if ( dm->tdim >= 0 ) {
      a->chunk[d] = tchunk;
      a->shard[d] = tchunk == 1 ? (size_t)z->time_shard : tchunk;  /* data: time_shard records */
      if ( d == 0 ) a->tdim = dm->tdim;
    } else {
      a->chunk[d] = dm->len > 0 ? dm->len : 1;
      a->shard[d] = 0;
      for (i=0; i<nzchunks; i++) {
        if ( strcmp(zchunks[i].name, dm->name) == 0 ) {
          if ( zchunks[i].len > 0 ) a->chunk[d] = zchunks[i].len;
          a->shard[d] = zchunks[i].shard;
          break;
        }
      }
      if ( a->shard[d] == 0 ) a->shard[d] = a->chunk[d];
    }
    if ( a->shard[d] % a->chunk[d] != 0 ) {
      fprintf(stderr, "Error: zarr: shard %zu of %s along %s is not a multiple of the chunk %zu\n",
              a->shard[d], name, dm->name, a->chunk[d]);
      free(a);
      return -1;
    }
  }
  z->arrays[z->narrays] = a;
  return z->narrays++;
}

static void set_text( zarray_t *a, const char *key, const char *v )
{
  set_attr(&a->attrs, key, json_text(v));
  a->dirty = 1;
}

static void set_fill_attrs( zarray_t *a, const double rmiss )
{
  sbuf_t b = {0};
  const int single = ( a->dtype == File_REAL4 );
  if ( a->dtype != File_REAL4 && a->dtype != File_REAL8 ) {  /* integers: xarray reads the value itself */
    sb_add(&b, "%lld", (long long)rmiss);
    set_attr(&a->attrs, "_FillValue", b.s);
    b.s = NULL; b.n = b.cap = 0;
    sb_add(&b, "%lld", (long long)rmiss);
    set_attr(&a->attrs, "missing_value", b.s);
    a->dirty = 1;
    return;
  }
  const double v = single ? (double)(float)rmiss : rmiss;
  sb_fill_b64(&b, v);
  set_attr(&a->attrs, "_FillValue", b.s);
  b.s = NULL; b.n = b.cap = 0;
  sb_real(&b, v, single);
  set_attr(&a->attrs, "missing_value", b.s);
  a->dirty = 1;
}

/* ------------------------------------------------------------------ files */

static int mkdirs( const char *path )  /* the directories above path */
{
  char p[ZPATH];
  char *s;
  strncpy(p, path, ZPATH-1);
  p[ZPATH-1] = '\0';
  for (s=p+1; *s; s++) {
    if ( *s != '/' ) continue;
    *s = '\0';
    if ( mkdir(p, 0755) != 0 && errno != EEXIST ) {
      fprintf(stderr, "Error: zarr: cannot make the directory %s: %s\n", p, strerror(errno));
      return ERROR_CODE;
    }
    *s = '/';
  }
  return SUCCESS_CODE;
}

static int write_file( const char *path, const void *buf, const size_t n, const int rank )
{
  char tmp[ZPATH+32];
  FILE *fp;
  snprintf(tmp, sizeof(tmp), "%s.tmp%d", path, rank);
  fp = fopen(tmp, "wb");
  if ( fp == NULL ) {
    if ( mkdirs(tmp) != SUCCESS_CODE ) return ERROR_CODE;
    fp = fopen(tmp, "wb");
  }
  if ( fp == NULL ) {
    fprintf(stderr, "Error: zarr: cannot write %s: %s\n", tmp, strerror(errno));
    return ERROR_CODE;
  }
  if ( ( n > 0 && fwrite(buf, 1, n, fp) != n ) | ( fclose(fp) != 0 ) ) {
    fprintf(stderr, "Error: zarr: cannot write %s: %s\n", tmp, strerror(errno));
    return ERROR_CODE;
  }
  if ( rename(tmp, path) != 0 ) {
    fprintf(stderr, "Error: zarr: cannot rename %s: %s\n", tmp, strerror(errno));
    return ERROR_CODE;
  }
  return SUCCESS_CODE;
}

/* crc32c (Castagnoli) of the shard index */
static uint32_t crc32c_tab[256];
static int crc32c_ready = 0;

static void crc32c_init( void )  /* by the main thread, before any writes */
{
  uint32_t i, c;
  int k;
  if ( crc32c_ready ) return;
  crc32c_ready = 1;
  for (i=0; i<256; i++) {
    c = i;
    for (k=0; k<8; k++) c = c & 1 ? ( c >> 1 ) ^ 0x82F63B78u : c >> 1;
    crc32c_tab[i] = c;
  }
}

static uint32_t crc32c( const unsigned char *p, const size_t n )
{
  uint32_t c = 0xFFFFFFFFu;
  size_t i;
  for (i=0; i<n; i++) c = crc32c_tab[(c ^ p[i]) & 0xFF] ^ ( c >> 8 );
  return c ^ 0xFFFFFFFFu;
}

static void shard_path( const zfile_t *z, const zarray_t *a, const size_t *ks, char *path )
{
  int n, d;
  n = snprintf(path, ZPATH, "%s/%s/c", z->path, a->name);
  for (d=0; d<a->ndims && n < ZPATH; d++) n += snprintf(path+n, ZPATH-n, "/%zu", ks[d]);
}

static size_t shard_nchunks( const zarray_t *a )
{
  size_t n = 1;
  int d;
  for (d=0; d<a->ndims; d++) n *= a->shard[d] / a->chunk[d];
  return n;
}

static void pend_free( zpend_t *p )
{
  size_t i;
  for (i=0; i<p->n; i++) free(p->data[i]);
  free(p->data);
  free(p->len);
  free(p);
}

/* write a shard: its chunks in order, then the index (offset, length per chunk; empty: all ones)
   and its crc32c, little endian */
static int shard_write( const zfile_t *z, const zarray_t *a, const zpend_t *p )
{
  char path[ZPATH];
  size_t i, total = 0, off = 0;
  unsigned char *buf;
  uint64_t *idx;
  uint32_t crc;
  int ret;
  for (i=0; i<p->n; i++) if ( p->data[i] ) total += p->len[i];
  buf = (unsigned char*) malloc(total + p->n*16 + 4);
  idx = (uint64_t*) malloc(p->n*16);
  for (i=0; i<p->n; i++) {
    if ( p->data[i] ) {
      memcpy(buf+off, p->data[i], p->len[i]);
      idx[2*i]   = off;
      idx[2*i+1] = p->len[i];
      off += p->len[i];
    } else {
      idx[2*i] = idx[2*i+1] = UINT64_MAX;
    }
  }
  memcpy(buf+off, idx, p->n*16);
  crc = crc32c(buf+off, p->n*16);
  memcpy(buf+off+p->n*16, &crc, 4);
  shard_path(z, a, p->ks, path);
  ret = write_file(path, buf, off + p->n*16 + 4, z->rank);
  free(idx);
  free(buf);
  return ret;
}

/* the chunks of a shard written earlier (a later chunk of the shard; the file of this process) */
static int shard_read( const zfile_t *z, const zarray_t *a, zpend_t *p )
{
  char path[ZPATH];
  FILE *fp;
  long size;
  unsigned char *buf;
  uint64_t *idx;
  uint32_t crc;
  size_t i;
  shard_path(z, a, p->ks, path);
  fp = fopen(path, "rb");
  if ( fp == NULL ) return SUCCESS_CODE;  /* none yet */
  fseek(fp, 0, SEEK_END);
  size = ftell(fp);
  fseek(fp, 0, SEEK_SET);
  if ( size < (long)(p->n*16 + 4) ) {
    fclose(fp);
    fprintf(stderr, "Error: zarr: broken shard %s\n", path);
    return ERROR_CODE;
  }
  buf = (unsigned char*) malloc(size);
  if ( fread(buf, 1, size, fp) != (size_t)size ) {
    fclose(fp);
    free(buf);
    fprintf(stderr, "Error: zarr: cannot read %s\n", path);
    return ERROR_CODE;
  }
  fclose(fp);
  idx = (uint64_t*) malloc(p->n*16);
  memcpy(idx, buf + size - p->n*16 - 4, p->n*16);
  memcpy(&crc, buf + size - 4, 4);
  if ( crc != crc32c(buf + size - p->n*16 - 4, p->n*16) ) {
    free(idx);
    free(buf);
    fprintf(stderr, "Error: zarr: shard index of %s does not match its crc32c\n", path);
    return ERROR_CODE;
  }
  for (i=0; i<p->n; i++) {
    if ( idx[2*i] == UINT64_MAX ) continue;
    p->len[i] = idx[2*i+1];
    p->data[i] = (unsigned char*) malloc(p->len[i] > 0 ? p->len[i] : 1);
    memcpy(p->data[i], buf + idx[2*i], p->len[i]);
    p->nfill++;
  }
  free(idx);
  free(buf);
  return SUCCESS_CODE;
}

/* write and drop the shards not complete (at a flush and at the close) */
static int shard_flush( zfile_t *z )
{
  int i, ret = SUCCESS_CODE;
  for (i=0; i<z->narrays; i++) {
    zarray_t *a = z->arrays[i];
    while ( a->pend ) {
      zpend_t *p = a->pend;
      if ( shard_write(z, a, p) != SUCCESS_CODE ) ret = ERROR_CODE;
      a->pend = p->next;
      pend_free(p);
    }
  }
  return ret;
}

enum { ZJ_CHUNK, ZJ_FLUSH };

typedef struct {
  int kind;
  zfile_t *z;
  zarray_t *a;
  size_t k[RANK_MAX];      /* chunk index */
  void *buf;               /* chunk data (stored type, C order) */
  size_t nbytes;
} zjob_t;

/* compress a chunk and put it into its shard (written when complete), or write the shards not
   complete; run by the writer thread (the output worker with "zarr:async=1"); frees the job */
static int zjob_run( void *arg )
{
  zjob_t *j = (zjob_t*) arg;
  int ret = 0;
#ifdef SCALE_ZARR
  if ( j->kind == ZJ_FLUSH ) {
    if ( shard_flush(j->z) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
  } else {
    zfile_t *z = j->z;
    zarray_t *a = j->a;
    size_t cap = j->nbytes + BLOSC_MAX_OVERHEAD, ks[RANK_MAX], idx = 0;
    unsigned char *out = (unsigned char*) malloc(cap);
    int csize = -1, d;
    zpend_t *p;
    if ( out != NULL && j->nbytes <= BLOSC_MAX_BUFFERSIZE )
      csize = blosc_compress_ctx(z->clevel, BLOSC_SHUFFLE, esize(a->dtype), j->nbytes, j->buf, out, cap, "zstd", 0, 1);
    if ( csize <= 0 ) {
      fprintf(stderr, "Error: zarr: blosc compression of %s failed (%d, %zu bytes)\n", a->name, csize, j->nbytes);
      free(out);
      ret = ZARR_JOB_ERROR;
    } else {
      for (d=0; d<a->ndims; d++) {
        size_t g = a->shard[d] / a->chunk[d];
        ks[d] = j->k[d] / g;
        idx = idx * g + j->k[d] % g;
      }
      for (p=a->pend; p; p=p->next) {
        for (d=0; d<a->ndims; d++) if ( p->ks[d] != ks[d] ) break;
        if ( d == a->ndims ) break;
      }
      if ( p == NULL ) {  /* a new shard, or one written before */
        p = (zpend_t*) calloc(1, sizeof(zpend_t));
        for (d=0; d<a->ndims; d++) p->ks[d] = ks[d];
        p->n = shard_nchunks(a);
        p->data = (unsigned char**) calloc(p->n, sizeof(unsigned char*));
        p->len = (size_t*) calloc(p->n, sizeof(size_t));
        if ( p->n > 1 && shard_read(z, a, p) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
        p->next = a->pend;
        a->pend = p;
      }
      if ( p->data[idx] ) free(p->data[idx]); else p->nfill++;
      p->data[idx] = out;
      p->len[idx] = csize;
      if ( p->nfill == p->n ) {  /* complete */
        zpend_t **q;
        if ( shard_write(z, a, p) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
        for (q=&a->pend; *q != p; q=&(*q)->next);
        *q = p->next;
        pend_free(p);
      }
    }
  }
#else
  ret = ZARR_JOB_ERROR;
#endif
  free(j->buf);
  free(j);
  return ret;
}

static int run_job( zfile_t *z, zjob_t *j )
{
  if ( z->async ) return file_aio_job_c(zjob_run, j, j->nbytes);
  return zjob_run(j) == 0 ? SUCCESS_CODE : ERROR_CODE;
}

/* write the chunk k of array a from buf (nbytes, stored type, C order); takes buf */
static int put_chunk( zfile_t *z, const zarray_t *a, const size_t *k, void *buf, const size_t nbytes )
{
  zjob_t *j = (zjob_t*) calloc(1, sizeof(zjob_t));
  int d;
  j->kind = ZJ_CHUNK;
  j->z = z;
  j->a = (zarray_t*) a;
  for (d=0; d<a->ndims; d++) j->k[d] = k[d];
  j->buf = buf;
  j->nbytes = nbytes;
  return run_job(z, j);
}

/* the shards not complete, after the chunks queued before */
static int put_flush( zfile_t *z )
{
  zjob_t *j = (zjob_t*) calloc(1, sizeof(zjob_t));
  j->kind = ZJ_FLUSH;
  j->z = z;
  return run_job(z, j);
}

/* ------------------------------------------------------------------ metadata (process 0) */

static void sb_attrs( sbuf_t *b, const zattr_t *a )
{
  int first = 1;
  sb_add(b, "{");
  for (; a; a=a->next) {
    sb_add(b, first ? "\n    " : ",\n    ");
    sb_str(b, a->key);
    sb_add(b, ": %s", a->json);
    first = 0;
  }
  sb_add(b, first ? "}" : "\n  }");
}

static int write_group_meta( zfile_t *z )
{
  char path[ZPATH];
  sbuf_t b = {0};
  int ret;
  sb_add(&b, "{\n  \"zarr_format\": 3,\n  \"node_type\": \"group\",\n  \"attributes\": ");
  sb_attrs(&b, z->gattrs);
  sb_add(&b, "\n}\n");
  snprintf(path, ZPATH, "%s/zarr.json", z->path);
  ret = write_file(path, b.s, b.n, z->rank);
  free(b.s);
  return ret;
}

static int write_array_meta( zfile_t *z, zarray_t *a )
{
  char path[ZPATH];
  sbuf_t b = {0};
  int d, ret;
  sb_add(&b, "{\n  \"zarr_format\": 3,\n  \"node_type\": \"array\",\n  \"shape\": [");
  for (d=0; d<a->ndims; d++) sb_add(&b, "%s%zu", d ? ", " : "", dim_len(z, a->dim[d]));
  sb_add(&b, "],\n  \"data_type\": \"%s\",\n", dtype_name(a->dtype));
  sb_add(&b, "  \"chunk_grid\": {\"name\": \"regular\", \"configuration\": {\"chunk_shape\": [");
  for (d=0; d<a->ndims; d++) sb_add(&b, "%s%zu", d ? ", " : "", a->shard[d]);
  sb_add(&b, "]}},\n  \"chunk_key_encoding\": {\"name\": \"default\", \"configuration\": {\"separator\": \"/\"}},\n");
  sb_add(&b, "  \"fill_value\": ");
  switch ( a->dtype ) {
  case File_REAL4: sb_real(&b, (double)(float)a->fill, 1); break;
  case File_REAL8: sb_real(&b, a->fill, 0); break;
  default:         sb_add(&b, "%lld", (long long)a->fill); break;
  }
  sb_add(&b, ",\n  \"codecs\": [{\"name\": \"sharding_indexed\", \"configuration\": {\"chunk_shape\": [");
  for (d=0; d<a->ndims; d++) sb_add(&b, "%s%zu", d ? ", " : "", a->chunk[d]);
  sb_add(&b, "], \"codecs\": [{\"name\": \"bytes\", \"configuration\": {\"endian\": \"little\"}}, "
             "{\"name\": \"blosc\", \"configuration\": {\"cname\": \"zstd\", \"clevel\": %d, \"shuffle\": \"shuffle\", "
             "\"typesize\": %zu, \"blocksize\": 0}}], "
             "\"index_codecs\": [{\"name\": \"bytes\", \"configuration\": {\"endian\": \"little\"}}, {\"name\": \"crc32c\"}], "
             "\"index_location\": \"end\"}}],\n", z->clevel, esize(a->dtype));
  sb_add(&b, "  \"attributes\": ");
  sb_attrs(&b, a->attrs);
  sb_add(&b, ",\n  \"dimension_names\": [");
  for (d=0; d<a->ndims; d++) {
    if ( d > 0 ) sb_add(&b, ", ");
    sb_str(&b, z->dims[a->dim[d]].name);
  }
  sb_add(&b, "]\n}\n");
  snprintf(path, ZPATH, "%s/%s/zarr.json", z->path, a->name);
  ret = write_file(path, b.s, b.n, z->rank);
  free(b.s);
  return ret;
}

/* the time coordinates of the records not written yet */
static int write_times( zfile_t *z, ztdim_t *t )
{
  long n = t->count + 1, c, i;
  for (c=t->written/ZTCHUNK; c*ZTCHUNK<n; c++) {
    double *v = (double*) malloc(sizeof(double)*ZTCHUNK);
    double *w = (double*) malloc(sizeof(double)*ZTCHUNK*2);
    size_t k[2];
    for (i=0; i<ZTCHUNK; i++) {
      long r = c*ZTCHUNK + i;
      v[i]     = r < n ? t->tend[r]   : NAN;
      w[2*i]   = r < n ? t->tstart[r] : NAN;
      w[2*i+1] = r < n ? t->tend[r]   : NAN;
    }
    k[0] = c; k[1] = 0;
    if ( put_chunk(z, z->arrays[t->arr_time], k, v, sizeof(double)*ZTCHUNK) != SUCCESS_CODE ) return ERROR_CODE;
    if ( t->arr_bnds < 0 ) free(w);
    else if ( put_chunk(z, z->arrays[t->arr_bnds], k, w, sizeof(double)*ZTCHUNK*2) != SUCCESS_CODE ) return ERROR_CODE;
  }
  t->written = n;
  return SUCCESS_CODE;
}

static int write_meta( zfile_t *z, const int all )
{
  int i;
  if ( z->rank != 0 ) return SUCCESS_CODE;
  if ( z->gdirty || all ) {
    if ( write_group_meta(z) != SUCCESS_CODE ) return ERROR_CODE;
    z->gdirty = 0;
  }
  for (i=0; i<z->ntdims; i++)
    if ( write_times(z, &z->tdims[i]) != SUCCESS_CODE ) return ERROR_CODE;
  for (i=0; i<z->narrays; i++) {
    zarray_t *a = z->arrays[i];
    int d, changed = 0;
    for (d=0; d<a->ndims; d++) if ( dim_len(z, a->dim[d]) != a->meta_shape[d] ) changed = 1;
    if ( all || a->dirty || changed ) {
      if ( write_array_meta(z, a) != SUCCESS_CODE ) return ERROR_CODE;
      a->dirty = 0;
      for (d=0; d<a->ndims; d++) a->meta_shape[d] = dim_len(z, a->dim[d]);
    }
  }
  return SUCCESS_CODE;
}

/* ------------------------------------------------------------------ data */

static int stage( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec )
{
  const zarray_t *a = z->arrays[ia];
  zstage_t *s = (zstage_t*) calloc(1, sizeof(zstage_t));
  size_t n = 1;
  int d;
  s->array = ia;
  s->ndims = a->ndims;
  for (d=0; d<a->ndims; d++) {
    s->start[d] = rs[d];
    s->count[d] = rc[d];
    n *= rc[d];
  }
  s->nbytes = n * esize(a->dtype);
  s->data = malloc(s->nbytes > 0 ? s->nbytes : 1);
  put_elems(s->data, a->dtype, data, sprec, n);
  if ( z->stage_tail ) z->stage_tail->next = s; else z->stage = s;
  z->stage_tail = s;
  return SUCCESS_CODE;
}

/* write the region rs..rs+rc (C order, global) of array ia from data (C order, sprec as in put_elems);
   a write that covers parts of chunks is staged if allowed (stage_ok), otherwise it is an error */
static int write_region_( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec,
                          const int stage_ok )
{
  const zarray_t *a = z->arrays[ia];
  const int nd = a->ndims;
  const size_t es = esize(a->dtype);
  size_t len[RANK_MAX], k0[RANK_MAX], k1[RANK_MAX], k[RANK_MAX], csz = es;
  int aligned = 1, d;

  for (d=0; d<nd; d++) {
    zdim_t *dm = &z->dims[a->dim[d]];
    if ( rc[d] == 0 ) return SUCCESS_CODE;
    if ( dm->grow && rs[d] + rc[d] > dm->len ) dm->len = rs[d] + rc[d];
    len[d] = dim_len(z, a->dim[d]);
    if ( rs[d] + rc[d] > len[d] ) {
      fprintf(stderr, "Error: zarr: write of %s out of the array (dimension %d: %zu + %zu > %zu)\n",
              a->name, d, rs[d], rc[d], len[d]);
      return ERROR_CODE;
    }
    if ( rs[d] % a->chunk[d] != 0 || ( rc[d] % a->chunk[d] != 0 && rs[d] + rc[d] != len[d] ) ) aligned = 0;
  }

  if ( ! aligned ) {
    if ( a->tdim >= 0 || ! stage_ok ) {
      fprintf(stderr, "Error: zarr: a write of %s does not cover whole chunks:", a->name);
      for (d=0; d<nd; d++) fprintf(stderr, " %s %zu+%zu (chunk %zu)", z->dims[a->dim[d]].name, rs[d], rc[d], a->chunk[d]);
      fprintf(stderr, "\n");
      return ERROR_CODE;
    }
    return stage(z, ia, rs, rc, data, sprec);
  }

  for (d=0; d<nd; d++) {
    k0[d] = rs[d] / a->chunk[d];
    k1[d] = ( rs[d] + rc[d] - 1 ) / a->chunk[d];
    k[d] = k0[d];
    csz *= a->chunk[d];
  }
  for (;;) {
    size_t o[RANK_MAX], lo[RANK_MAX], hi[RANK_MAX];
    int part = 0;
    void *buf = malloc(csz);
    for (d=0; d<nd; d++) {
      o[d]  = k[d] * a->chunk[d];
      lo[d] = o[d] > rs[d] ? o[d] : rs[d];
      hi[d] = o[d] + a->chunk[d] < rs[d] + rc[d] ? o[d] + a->chunk[d] : rs[d] + rc[d];
      if ( lo[d] > o[d] || hi[d] < o[d] + a->chunk[d] ) part = 1;
    }
    if ( part ) fill_elems(buf, a->dtype, a->fill, csz/es);
    copy_box(buf, o, a->chunk, data, rs, rc, sprec, lo, hi, nd, a->dtype);
    if ( put_chunk(z, a, k, buf, csz) != SUCCESS_CODE ) return ERROR_CODE;
    for (d=nd-1; d>=0; d--) {
      if ( ++k[d] <= k1[d] ) break;
      k[d] = k0[d];
    }
    if ( d < 0 ) break;
  }
  return SUCCESS_CODE;
}

static int write_region( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec )
{
  return write_region_(z, ia, rs, rc, data, sprec, 1);
}

/* send the staged writes to process 0, which writes the chunks they touch (collective) */
static int gather_stage( zfile_t *z )
{
  const size_t hdr = 2*sizeof(int32_t) + (2*RANK_MAX+1)*sizeof(uint64_t);
  size_t mylen = 0, off;
  char *mine, *all = NULL;
  int *lens = NULL, *displs = NULL, n32, i, ret = SUCCESS_CODE;
  zstage_t *s;

  for (s=z->stage; s; s=s->next) mylen += hdr + s->nbytes;
  if ( mylen > (size_t)INT32_MAX ) {
    fprintf(stderr, "Error: zarr: too much staged data (%zu bytes)\n", mylen);
    return ERROR_CODE;
  }
  mine = (char*) malloc(mylen > 0 ? mylen : 1);
  off = 0;
  while ( z->stage ) {
    int32_t h[2];
    uint64_t v[2*RANK_MAX+1];
    int d;
    s = z->stage;
    h[0] = s->array; h[1] = s->ndims;
    for (d=0; d<RANK_MAX; d++) {
      v[d]          = d < s->ndims ? s->start[d] : 0;
      v[RANK_MAX+d] = d < s->ndims ? s->count[d] : 0;
    }
    v[2*RANK_MAX] = s->nbytes;
    memcpy(mine+off, h, sizeof(h)); off += sizeof(h);
    memcpy(mine+off, v, sizeof(v)); off += sizeof(v);
    memcpy(mine+off, s->data, s->nbytes); off += s->nbytes;
    z->stage = s->next;
    free(s->data);
    free(s);
  }
  z->stage_tail = NULL;

  n32 = (int) mylen;
  if ( z->rank == 0 ) {
    lens   = (int*) malloc(sizeof(int)*z->size);
    displs = (int*) malloc(sizeof(int)*z->size);
  }
  MPI_Gather(&n32, 1, MPI_INT, lens, 1, MPI_INT, 0, z->comm);
  if ( z->rank == 0 ) {
    size_t total = 0;
    for (i=0; i<z->size; i++) {
      if ( total + lens[i] > (size_t)INT32_MAX ) {
        fprintf(stderr, "Error: zarr: too much staged data\n");
        ret = ERROR_CODE;
      }
      displs[i] = (int) total;
      total += lens[i];
    }
    all = (char*) malloc(total > 0 ? total : 1);
    MPI_Gatherv(mine, n32, MPI_CHAR, all, lens, displs, MPI_CHAR, 0, z->comm);
    if ( ret == SUCCESS_CODE && total > 0 ) {
      /* every array touched: whole array assembled, then the chunks touched are written */
      int ia;
      for (ia=0; ia<z->narrays && ret==SUCCESS_CODE; ia++) {
        zarray_t *a = z->arrays[ia];
        size_t len[RANK_MAX], zero[RANK_MAX], nk[RANK_MAX], ntot = 1, nchunks = 1, es = esize(a->dtype);
        char *full = NULL, *touched = NULL;
        int d;
        for (d=0; d<a->ndims; d++) {
          len[d] = dim_len(z, a->dim[d]);
          zero[d] = 0;
          nk[d] = ( len[d] + a->chunk[d] - 1 ) / a->chunk[d];
          ntot *= len[d];
          nchunks *= nk[d];
        }
        for (off=0; off<total; ) {
          int32_t h[2];
          uint64_t v[2*RANK_MAX+1];
          size_t rs[RANK_MAX], rc[RANK_MAX], k0[RANK_MAX], k1[RANK_MAX], k[RANK_MAX];
          memcpy(h, all+off, sizeof(h));
          memcpy(v, all+off+sizeof(h), sizeof(v));
          if ( h[0] == ia ) {
            const char *data = all + off + hdr;
            size_t hi[RANK_MAX];
            if ( full == NULL ) {
              full = (char*) malloc(ntot*es > 0 ? ntot*es : 1);
              touched = (char*) calloc(nchunks, 1);
              fill_elems(full, a->dtype, a->fill, ntot);
            }
            for (d=0; d<a->ndims; d++) {
              rs[d] = v[d];
              rc[d] = v[RANK_MAX+d];
              hi[d] = rs[d] + rc[d];
              k0[d] = rs[d] / a->chunk[d];
              k1[d] = ( hi[d] - 1 ) / a->chunk[d];
              k[d] = k0[d];
            }
            copy_box(full, zero, len, data, rs, rc, 0, rs, hi, a->ndims, a->dtype);
            for (;;) {  /* mark the chunks touched */
              size_t idx = 0;
              for (d=0; d<a->ndims; d++) idx = idx * nk[d] + k[d];
              touched[idx] = 1;
              for (d=a->ndims-1; d>=0; d--) {
                if ( ++k[d] <= k1[d] ) break;
                k[d] = k0[d];
              }
              if ( d < 0 ) break;
            }
          }
          off += hdr + v[2*RANK_MAX];
        }
        if ( full != NULL ) {
          size_t c, csz = es;
          for (d=0; d<a->ndims; d++) csz *= a->chunk[d];
          for (c=0; c<nchunks && ret==SUCCESS_CODE; c++) {
            size_t k[RANK_MAX], o[RANK_MAX], hi[RANK_MAX], rem = c;
            void *buf;
            if ( ! touched[c] ) continue;
            for (d=a->ndims-1; d>=0; d--) {
              k[d] = rem % nk[d];
              rem /= nk[d];
            }
            for (d=0; d<a->ndims; d++) {
              o[d] = k[d] * a->chunk[d];
              hi[d] = o[d] + a->chunk[d] < len[d] ? o[d] + a->chunk[d] : len[d];
            }
            buf = malloc(csz);
            fill_elems(buf, a->dtype, a->fill, csz/es);
            copy_box(buf, o, a->chunk, full, zero, len, 0, o, hi, a->ndims, a->dtype);
            ret = put_chunk(z, a, k, buf, csz);
          }
          free(full);
          free(touched);
        }
      }
    }
    free(all);
    free(lens);
    free(displs);
  } else {
    MPI_Gatherv(mine, n32, MPI_CHAR, NULL, NULL, NULL, MPI_CHAR, 0, z->comm);
  }
  free(mine);
  return ret;
}

/* ------------------------------------------------------------------ API */

static int remove_entry( const char *path, const struct stat *sb, int flag, struct FTW *ftw )
{
  (void)sb; (void)flag; (void)ftw;
  return remove(path);
}

/* remove an earlier store of the same name and make the directory (process 0) */
static int prepare_store( const char *path )
{
  struct stat st;
  char meta[File_HLONG+32];
  if ( stat(path, &st) == 0 ) {
    snprintf(meta, sizeof(meta), "%s/zarr.json", path);
    if ( ! S_ISDIR(st.st_mode) || access(meta, F_OK) != 0 ) {
      fprintf(stderr, "Error: zarr: %s exists and is not a Zarr store\n", path);
      return ERROR_CODE;
    }
    if ( nftw(path, remove_entry, 64, FTW_DEPTH | FTW_PHYS) != 0 ) {
      fprintf(stderr, "Error: zarr: cannot remove the earlier store %s: %s\n", path, strerror(errno));
      return ERROR_CODE;
    }
  }
  if ( mkdirs(path) != SUCCESS_CODE ) return ERROR_CODE;
  if ( mkdir(path, 0755) != 0 && errno != EEXIST ) {
    fprintf(stderr, "Error: zarr: cannot make %s: %s\n", path, strerror(errno));
    return ERROR_CODE;
  }
  return SUCCESS_CODE;
}

int zarr_create( zfile_t **zp, const char *fname, MPI_Comm comm )
{
  zfile_t *z;
  size_t len = strlen(fname);
  int err = SUCCESS_CODE;
#ifndef SCALE_ZARR
  fprintf(stderr, "Error: Zarr output was requested, but SCALE was built without Zarr support (SCALE_BLOSC)\n");
  return ERROR_CODE;
#endif
  if ( len + 6 > File_HLONG ) return ERROR_CODE;
  z = (zfile_t*) calloc(1, sizeof(zfile_t));
  strcpy(z->path, fname);
  if ( len < 5 || strcmp(fname+len-5, ".zarr") != 0 ) strcat(z->path, ".zarr");
  if ( comm == MPI_COMM_NULL ) comm = MPI_COMM_SELF;
  MPI_Comm_dup(comm, &z->comm);
  MPI_Comm_rank(z->comm, &z->rank);
  MPI_Comm_size(z->comm, &z->size);
  z->clevel = 2;
  z->time_shard = 1;
  z->time_bounds = 1;
  crc32c_init();
  z->gdirty = 1;
  if ( z->rank == 0 ) err = prepare_store(z->path);
  MPI_Bcast(&err, 1, MPI_INT, 0, z->comm);
  if ( err != SUCCESS_CODE ) {
    MPI_Comm_free(&z->comm);
    free(z);
    return ERROR_CODE;
  }
  *zp = z;
  return SUCCESS_CODE;
}

int zarr_set_option( zfile_t *z, const char *key, const char *val )
{
  if ( strcmp(key, "async") == 0 ) {
    z->async = atoi(val) != 0;
  } else if ( strcmp(key, "time_shard") == 0 ) {
    z->time_shard = atoi(val);
    if ( z->time_shard < 1 ) return ERROR_CODE;
  } else if ( strcmp(key, "time_bounds") == 0 ) {
    z->time_bounds = atoi(val) != 0;
  } else if ( strcmp(key, "clevel") == 0 ) {
    z->clevel = atoi(val);
    if ( z->clevel < 0 || z->clevel > 9 ) return ERROR_CODE;
  } else {
    return ERROR_CODE;
  }
  return SUCCESS_CODE;
}

int zarr_set_tunits( zfile_t *z, const char *time_units, const char *calendar )
{
  strncpy(z->time_units, time_units, File_HMID);
  strncpy(z->calendar, calendar, File_HSHORT);
  return SUCCESS_CODE;
}

int zarr_set_attribute( zfile_t *z, const char *vname, const char *key,
                        const int type, const void *value, const int len )
{
  char *json = type == File_TEXT ? json_text((const char*)value) : json_values(type, value, len);
  int ia;
  if ( strcmp(vname, "global") == 0 ) {
    set_attr(&z->gattrs, key, json);
    z->gdirty = 1;
    return SUCCESS_CODE;
  }
  ia = find_array(z, vname);
  if ( ia < 0 ) {
    fprintf(stderr, "Error: zarr: attribute %s of %s, which is not defined\n", key, vname);
    free(json);
    return ERROR_CODE;
  }
  set_attr(&z->arrays[ia]->attrs, key, json);
  z->arrays[ia]->dirty = 1;
  return SUCCESS_CODE;
}

int zarr_add_associatedvariable( zfile_t *z, const char *vname )
{
  if ( find_array(z, vname) >= 0 ) return ALREADY_EXISTED_CODE;
  return new_array(z, vname, File_INTEGER4, 0, NULL, NC_FILL_INT_, 1) < 0 ? ERROR_CODE : SUCCESS_CODE;
}

static double axis_fill( const int dtype )
{
  return dtype == File_REAL4 ? (double)NC_FILL_FLOAT_ : NC_FILL_DOUBLE_;
}

int zarr_put_axis( zfile_t *z, const char *name, const char *desc, const char *units,
                   const char *dim_name, const int dtype, const void *val, const int size,
                   const int precision )
{
  int d, ia;
  size_t rs = 0, rc = size;
  if ( find_array(z, name) >= 0 ) return ALREADY_EXISTED_CODE;
  d = find_dim(z, dim_name);
  if ( d < 0 ) d = new_dim(z, dim_name, size, -1);
  if ( d < 0 ) return ERROR_CODE;
  ia = new_array(z, name, dtype, 1, &d, axis_fill(dtype), 1);
  if ( ia < 0 ) return ERROR_CODE;
  if ( strlen(desc)  > 0 ) set_text(z->arrays[ia], "long_name", desc);
  if ( strlen(units) > 0 ) set_text(z->arrays[ia], "units", units);
  if ( z->rank != 0 ) return SUCCESS_CODE;  /* the same values on every process */
  return write_region(z, ia, &rs, &rc, val, precision);
}

int zarr_def_axis( zfile_t *z, const char *name, const char *desc, const char *units,
                   const char *dim_name, const int dtype, const int dim_size, const int bounds )
{
  int d, ia;
  if ( find_array(z, name) >= 0 ) return ALREADY_EXISTED_CODE;
  d = find_dim(z, dim_name);
  if ( d < 0 ) d = new_dim(z, dim_name, dim_size, -1);
  if ( d < 0 ) return ERROR_CODE;
  ia = new_array(z, name, dtype, 1, &d, axis_fill(dtype), 1);
  if ( ia < 0 ) return ERROR_CODE;
  if ( strlen(desc)  > 0 ) set_text(z->arrays[ia], "long_name", desc);
  if ( strlen(units) > 0 ) set_text(z->arrays[ia], "units", units);
  if ( bounds ) {
    char buf[File_HSHORT+8];
    int dd[2];
    dd[0] = d;
    dd[1] = find_dim(z, "nv");
    if ( dd[1] < 0 ) dd[1] = new_dim(z, "nv", 2, -1);
    if ( dd[1] < 0 ) return ERROR_CODE;
    snprintf(buf, sizeof(buf), "%s_bnds", dim_name);
    set_text(z->arrays[ia], "bounds", buf);
    if ( new_array(z, buf, File_REAL8, 2, dd, NC_FILL_DOUBLE_, 1) < 0 ) return ERROR_CODE;
  }
  return SUCCESS_CODE;
}

int zarr_write_axis( zfile_t *z, const char *name, const void *val, const int precision,
                     const int *start, const int *count )
{
  int ia = find_array(z, name);
  size_t rs, rc;
  if ( ia < 0 ) {
    fprintf(stderr, "Error: zarr: axis %s is not defined\n", name);
    return ERROR_CODE;
  }
  rs = start[0];
  rc = count[0];
  return write_region(z, ia, &rs, &rc, val, precision);
}

static int coord_dims( zfile_t *z, const char **dim_names, const int ndims, int *dim )
{
  int i;
  for (i=0; i<ndims; i++) {
    dim[ndims-i-1] = find_dim(z, dim_names[i]);
    if ( dim[ndims-i-1] < 0 ) {
      fprintf(stderr, "Error: zarr: dimension %s is not defined\n", dim_names[i]);
      return ERROR_CODE;
    }
  }
  return SUCCESS_CODE;
}

int zarr_def_associatedcoordinate( zfile_t *z, const char *name, const char *desc,
                                   const char *units, const char **dim_names, const int ndims,
                                   const int dtype )
{
  int dim[RANK_MAX], ia;
  if ( find_array(z, name) >= 0 ) return ALREADY_EXISTED_CODE;
  if ( ndims > RANK_MAX || coord_dims(z, dim_names, ndims, dim) != SUCCESS_CODE ) return ERROR_CODE;
  ia = new_array(z, name, dtype, ndims, dim, axis_fill(dtype), 1);
  if ( ia < 0 ) return ERROR_CODE;
  if ( strlen(desc)  > 0 ) set_text(z->arrays[ia], "long_name", desc);
  if ( strlen(units) > 0 ) set_text(z->arrays[ia], "units", units);
  return SUCCESS_CODE;
}

int zarr_put_associatedcoordinate( zfile_t *z, const char *name, const char *desc,
                                   const char *units, const char **dim_names, const int ndims,
                                   const int dtype, const void *val, const int precision )
{
  int ret = zarr_def_associatedcoordinate(z, name, desc, units, dim_names, ndims, dtype);
  int ia, d;
  size_t rs[RANK_MAX], rc[RANK_MAX];
  if ( ret != SUCCESS_CODE ) return ret;
  if ( z->rank != 0 ) return SUCCESS_CODE;  /* the same values on every process */
  ia = find_array(z, name);
  for (d=0; d<ndims; d++) {
    rs[d] = 0;
    rc[d] = dim_len(z, z->arrays[ia]->dim[d]);
  }
  return write_region(z, ia, rs, rc, val, precision);
}

int zarr_write_associatedcoordinate( zfile_t *z, const char *name, const void *val,
                                     const int ndims, const int precision,
                                     const int *start, const int *count )
{
  int ia = find_array(z, name), d;
  size_t rs[RANK_MAX], rc[RANK_MAX];
  if ( ia < 0 ) {
    fprintf(stderr, "Error: zarr: coordinate %s is not defined\n", name);
    return ERROR_CODE;
  }
  if ( ndims != z->arrays[ia]->ndims ) return ERROR_CODE;
  for (d=0; d<ndims; d++) {  /* already in C order */
    rs[d] = start[d];
    rc[d] = count[d];
  }
  return write_region(z, ia, rs, rc, val, precision);
}

/* the time dimension of interval tint, defined with its coordinates when first used */
static int get_tdim( zfile_t *z, const double tint )
{
  ztdim_t *t;
  char buf[File_HSHORT+8];
  int i, d, dd[2];
  for (i=0; i<z->ntdims; i++) if ( z->tdims[i].tint == tint ) return i;
  if ( z->ntdims >= ZMAX_TDIMS ) return -1;
  t = &z->tdims[z->ntdims];
  memset(t, 0, sizeof(ztdim_t));
  if ( z->ntdims == 0 ) strcpy(t->name, "time");
  else                  sprintf(t->name, "time%d", z->ntdims);
  t->tint = tint;
  t->count = -1;
  t->cap = 1024;
  t->tend   = (double*) malloc(sizeof(double)*t->cap);
  t->tstart = (double*) malloc(sizeof(double)*t->cap);
  d = new_dim(z, t->name, 0, z->ntdims);
  if ( d < 0 ) return -1;
  t->dim = d;
  dd[0] = d;
  dd[1] = find_dim(z, "nv");
  if ( dd[1] < 0 ) dd[1] = new_dim(z, "nv", 2, -1);
  if ( dd[1] < 0 ) return -1;
  z->ntdims++;
  t->arr_time = new_array(z, t->name, File_REAL8, 1, dd, NAN, ZTCHUNK);
  if ( t->arr_time < 0 ) return -1;
  set_text(z->arrays[t->arr_time], "long_name", "time");
  set_text(z->arrays[t->arr_time], "units", z->time_units);
  if ( strlen(z->calendar) > 0 ) set_text(z->arrays[t->arr_time], "calendar", z->calendar);
  t->arr_bnds = -1;
  if ( z->time_bounds ) {
    snprintf(buf, sizeof(buf), "%s_bnds", t->name);
    set_text(z->arrays[t->arr_time], "bounds", buf);
    t->arr_bnds = new_array(z, buf, File_REAL8, 2, dd, NAN, ZTCHUNK);
    if ( t->arr_bnds < 0 ) return -1;
  }
  return z->ntdims - 1;
}

int zarr_add_variable( zfile_t *z, int *vid, const char *varname, const char *desc,
                       const char *units, const char *stdname, const char **dims,
                       const int ndims, const int dtype, const double tint, const bool tavg )
{
  int dim[RANK_MAX], ndims_t = ndims, nndims = 0, has_assoc = 0, i, j, k, it = -1, ia;
  char coord[File_HMID+1];
  zarray_t *a;

  if ( find_array(z, varname) >= 0 ) {
    fprintf(stderr, "Error: zarr: variable %s is already defined\n", varname);
    return ERROR_CODE;
  }
  if ( tint > 0.0 ) {
    it = get_tdim(z, tint);
    if ( it < 0 ) return ERROR_CODE;
    ndims_t++;
    dim[0] = z->tdims[it].dim;
  }
  if ( ndims_t > RANK_MAX ) return ERROR_CODE;
  /* dimensions in C order; a name that is not a dimension is an associated coordinate */
  for (i=0; i<ndims; i++) {
    int d = find_dim(z, dims[i]);
    if ( d >= 0 ) {
      int new = 1;
      for (k=0; k<nndims; k++) if ( dim[ndims_t-1-k] == d ) new = 0;
      if ( new ) dim[ndims_t-(++nndims)] = d;
    } else {
      const zarray_t *ac;
      int ic = find_array(z, dims[i]);
      if ( ic < 0 ) {
        fprintf(stderr, "Error: zarr: %s of %s is neither a dimension nor a coordinate\n", dims[i], varname);
        return ERROR_CODE;
      }
      ac = z->arrays[ic];
      for (j=ac->ndims-1; j>=0; j--) {
        int new = 1;
        for (k=0; k<nndims; k++) if ( dim[ndims_t-1-k] == ac->dim[j] ) new = 0;
        if ( new ) {
          if ( nndims >= ndims ) {
            fprintf(stderr, "Error: zarr: invalid associated coordinates of %s\n", varname);
            return ERROR_CODE;
          }
          dim[ndims_t-(++nndims)] = ac->dim[j];
        }
      }
      has_assoc = 1;
    }
  }
  if ( nndims != ndims ) {
    fprintf(stderr, "Error: zarr: invalid associated coordinates of %s: %d %d\n", varname, nndims, ndims);
    return ERROR_CODE;
  }

  ia = new_array(z, varname, dtype, ndims_t, dim, RMISS, 1);
  if ( ia < 0 ) return ERROR_CODE;
  a = z->arrays[ia];
  if ( strlen(desc)    > 0 ) set_text(a, "long_name", desc);
  if ( strlen(units)   > 0 ) set_text(a, "units", units);
  if ( strlen(stdname) > 0 ) set_text(a, "standard_name", stdname);
  set_fill_attrs(a, RMISS);
  if ( has_assoc ) {
    strcpy(coord, dims[0]);
    for (i=1; i<ndims; i++) {
      if ( strlen(coord) + strlen(dims[i]) + 1 < File_HMID ) {
        strcat(coord, " ");
        strcat(coord, dims[i]);
      }
    }
    if ( it >= 0 && strlen(coord) + 6 < File_HMID ) {
      strcat(coord, " ");
      strcat(coord, z->tdims[it].name);
    }
    set_text(a, "coordinates", coord);
  }
  if ( tavg && it >= 0 ) {
    char buf[File_HSHORT+16];
    snprintf(buf, sizeof(buf), "%s: mean", z->tdims[it].name);
    set_text(a, "cell_methods", buf);
  }
  *vid = ia;
  return SUCCESS_CODE;
}

int zarr_write_data( zfile_t *z, const int vid, const void *var, const double t_start,
                     const double t_end, const int ndims, const int precision,
                     const int *start, const int *count )
{
  zarray_t *a;
  size_t rs[RANK_MAX], rc[RANK_MAX];
  int nsp, d;
  if ( vid < 0 || vid >= z->narrays ) return ERROR_CODE;
  a = z->arrays[vid];
  nsp = a->ndims - ( a->tdim >= 0 ? 1 : 0 );
  if ( ndims != nsp ) {
    fprintf(stderr, "Error: zarr: %s has %d dimensions, written with %d\n", a->name, nsp, ndims);
    return ERROR_CODE;
  }
  if ( precision != 4 && precision != 8 ) return ERROR_CODE;
  if ( a->tdim >= 0 ) {
    ztdim_t *t = &z->tdims[a->tdim];
    long n;
    if ( t->count < 0 || t_end > t->t + TEPS_ZARR ) {  /* the next record */
      t->count++;
      t->t = t_end;
      if ( (size_t)t->count >= t->cap ) {
        t->cap *= 2;
        t->tend   = (double*) realloc(t->tend,   sizeof(double)*t->cap);
        t->tstart = (double*) realloc(t->tstart, sizeof(double)*t->cap);
      }
      t->tend[t->count]   = t_end;
      t->tstart[t->count] = t_start;
      n = t->count;
    } else {
      for (n=t->count; n>=0; n--) if ( fabs(t->tend[n] - t_end) < TEPS_ZARR ) break;
      if ( n < 0 ) {
        fprintf(stderr, "Error: zarr: cannot find time %f of %s\n", t_end, a->name);
        return ERROR_CODE;
      }
    }
    rs[0] = n;
    rc[0] = 1;
  }
  for (d=0; d<ndims; d++) {  /* Fortran order, 1-based, to C order */
    rs[a->ndims-d-1] = start[d] - 1;
    rc[a->ndims-d-1] = count[d];
  }
  return write_region(z, vid, rs, rc, var, precision);
}

int zarr_flush( zfile_t *z )
{
  if ( z->nflush++ == 0 ) {  /* the axes and coordinates are written before the first flush */
    if ( gather_stage(z) != SUCCESS_CODE ) return ERROR_CODE;
  }
  if ( write_meta(z, 0) != SUCCESS_CODE ) return ERROR_CODE;
  return put_flush(z);
}

int zarr_close( zfile_t *z, const int abort )
{
  int ret = SUCCESS_CODE, i;
  z->async = 0;  /* the output worker has finished (file_close_c); the rest is written here */
  if ( ! abort ) {
    if ( gather_stage(z) != SUCCESS_CODE ) ret = ERROR_CODE;
    for (i=0; i<z->ndims; i++) {  /* a growing dimension: the longest of all processes */
      uint64_t l = z->dims[i].len, lmax;
      if ( ! z->dims[i].grow ) continue;
      MPI_Allreduce(&l, &lmax, 1, MPI_UINT64_T, MPI_MAX, z->comm);
      z->dims[i].len = lmax;
    }
    for (i=0; i<z->ntdims; i++) {
      long c = z->tdims[i].count, cmax;
      MPI_Allreduce(&c, &cmax, 1, MPI_LONG, MPI_MAX, z->comm);
      if ( c < cmax && z->rank == 0 ) {
        fprintf(stderr, "Error: zarr: process 0 has %ld records of %s, another process %ld\n",
                c + 1, z->tdims[i].name, cmax + 1);
        ret = ERROR_CODE;
      }
    }
    if ( write_meta(z, 1) != SUCCESS_CODE ) ret = ERROR_CODE;
  }
  if ( shard_flush(z) != SUCCESS_CODE ) ret = ERROR_CODE;  /* the output worker has finished (file_close_c) */
  for (i=0; i<z->narrays; i++) {
    free_attrs(z->arrays[i]->attrs);
    free(z->arrays[i]);
  }
  for (i=0; i<z->ntdims; i++) {
    free(z->tdims[i].tend);
    free(z->tdims[i].tstart);
  }
  while ( z->stage ) {
    zstage_t *s = z->stage->next;
    free(z->stage->data);
    free(z->stage);
    z->stage = s;
  }
  free_attrs(z->gattrs);
  if ( ! abort ) MPI_Comm_free(&z->comm);
  free(z);
  return ret;
}

/* ------------------------------------------------------------------ direct use (SD history) */

/* a dimension; length 0: grows with the writes of each process (the longest at the close) */
int zarr_def_dim( zfile_t *z, const char *name, const int len )
{
  int d;
  if ( find_dim(z, name) >= 0 ) return ALREADY_EXISTED_CODE;
  d = new_dim(z, name, len, -1);
  if ( d < 0 ) return ERROR_CODE;
  z->dims[d].grow = ( len == 0 );
  return SUCCESS_CODE;
}

/* an array with the dimensions dims (Fortran order), and a time dimension first if tint > 0;
   fill: the fill value, also written as the attributes _FillValue and missing_value if fill_attr */
int zarr_def_var( zfile_t *z, int *vid, const char *name, const int dtype, const char **dims,
                  const int ndims, const double tint, const double fill, const int fill_attr )
{
  int dim[RANK_MAX], ndims_t = ndims, i, it = -1, ia;
  if ( find_array(z, name) >= 0 ) {
    fprintf(stderr, "Error: zarr: %s is already defined\n", name);
    return ERROR_CODE;
  }
  if ( tint > 0.0 ) {
    it = get_tdim(z, tint);
    if ( it < 0 ) return ERROR_CODE;
    dim[0] = z->tdims[it].dim;
    ndims_t++;
  }
  if ( ndims_t > RANK_MAX ) return ERROR_CODE;
  for (i=0; i<ndims; i++) {
    int d = find_dim(z, dims[i]);
    if ( d < 0 ) {
      fprintf(stderr, "Error: zarr: dimension %s of %s is not defined\n", dims[i], name);
      return ERROR_CODE;
    }
    dim[ndims_t-1-i] = d;
  }
  ia = new_array(z, name, dtype, ndims_t, dim, fill, 1);
  if ( ia < 0 ) return ERROR_CODE;
  if ( fill_attr ) set_fill_attrs(z->arrays[ia], fill);
  *vid = ia;
  return SUCCESS_CODE;
}

/* write data at start (Fortran order, 1-based) with count, converted to the type of the array as netCDF
   does (sprec 4: float, 8: double, 0: already of the type of the array); if pad > count[0],
   the first (fastest) dimension is filled up to pad with the fill value, so that whole chunks are
   written. Parts of chunks are an error here (no data are sent between processes), so that this
   may be called by the output worker. */
int zarr_write_typed( zfile_t *z, const int vid, const void *data, const int sprec, const double t_start,
                      const double t_end, const int ndims, const int *start, const int *count, const int pad )
{
  zarray_t *a;
  size_t rs[RANK_MAX], rc[RANK_MAX], es, n = 1, m;
  int nsp, d, ret;
  void *buf = NULL, *conv = NULL;
  const void *src = data;
  if ( vid < 0 || vid >= z->narrays ) return ERROR_CODE;
  a = z->arrays[vid];
  es = esize(a->dtype);
  nsp = a->ndims - ( a->tdim >= 0 ? 1 : 0 );
  if ( ndims != nsp ) {
    fprintf(stderr, "Error: zarr: %s has %d dimensions, written with %d\n", a->name, nsp, ndims);
    return ERROR_CODE;
  }
  if ( a->tdim >= 0 ) {
    ztdim_t *t = &z->tdims[a->tdim];
    long r;
    if ( t->count < 0 || t_end > t->t + TEPS_ZARR ) {
      t->count++;
      t->t = t_end;
      if ( (size_t)t->count >= t->cap ) {
        t->cap *= 2;
        t->tend   = (double*) realloc(t->tend,   sizeof(double)*t->cap);
        t->tstart = (double*) realloc(t->tstart, sizeof(double)*t->cap);
      }
      t->tend[t->count]   = t_end;
      t->tstart[t->count] = t_start;
      r = t->count;
    } else {
      for (r=t->count; r>=0; r--) if ( fabs(t->tend[r] - t_end) < TEPS_ZARR ) break;
      if ( r < 0 ) {
        fprintf(stderr, "Error: zarr: cannot find time %f of %s\n", t_end, a->name);
        return ERROR_CODE;
      }
    }
    rs[0] = r;
    rc[0] = 1;
  }
  for (d=0; d<ndims; d++) {
    rs[a->ndims-d-1] = start[d] - 1;
    rc[a->ndims-d-1] = count[d];
  }
  if ( sprec != 0 ) {  /* to the type of the array */
    size_t ne = 1;
    for (d=0; d<ndims; d++) ne *= count[d];
    conv = malloc(ne*es > 0 ? ne*es : 1);
    put_elems(conv, a->dtype, data, sprec, ne);
    data = conv;
    src = conv;
  }
  if ( ndims > 0 && pad > count[0] ) {  /* fill the first Fortran dimension up to pad */
    size_t rows = 1, i;
    for (d=1; d<ndims; d++) rows *= count[d];
    m = (size_t) pad;
    buf = malloc(rows*m*es > 0 ? rows*m*es : 1);
    fill_elems(buf, a->dtype, a->fill, rows*m);
    for (i=0; i<rows; i++) memcpy((char*)buf + i*m*es, (const char*)data + i*count[0]*es, count[0]*es);
    rc[a->ndims-1] = m;
    src = buf;
  }
  for (d=0; d<a->ndims; d++) n *= rc[d];
  (void)n;
  ret = write_region_(z, vid, rs, rc, src, 0, 0);
  free(buf);
  free(conv);
  return ret;
}
