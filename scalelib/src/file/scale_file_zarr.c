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
 *
 * Reading (zarr_open, by file_open_zarr_c): each process opens the store on its own and reads
 * any region of an array (global start and count), from the chunks that the region overlaps; all of
 * them must be in the store (the data of restart and initial files: a missing one is an error).
 * Stores as written here are read: arrays sharded with sharding_indexed (chunks: bytes and blosc;
 * index: bytes and crc32c) or not sharded (bytes and blosc), without time dimensions.
 */
#define _GNU_SOURCE
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <ftw.h>
#include <pthread.h>
#include <sched.h>
#include <stdarg.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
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
  size_t meta_shape[RANK_MAX]; /* shape in the metadata last written; of the store when reading */
  /* reading (zarr_open) */
  struct jv *meta;         /* the metadata document */
  int rd_sharded;          /* sharding_indexed; otherwise one chunk per file */
  int rd_blosc;            /* chunks compressed with blosc */
  int rd_crc;              /* shard index followed by its crc32c */
  int rd_index_start;      /* shard index at the start of the shard */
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
  int readonly;            /* opened by zarr_open */
  struct jv *gmeta;        /* metadata document of the group (reading) */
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

/* an array by the name in datainfo_t (File_HSHORT characters, without a terminator if that long) */
static int find_array_dinfo( const zfile_t *z, const char *name )
{
  const size_t n = strnlen(name, File_HSHORT);
  int i;
  for (i=0; i<z->narrays; i++)
    if ( strlen(z->arrays[i]->name) == n && strncmp(z->arrays[i]->name, name, n) == 0 ) return i;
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
#ifdef SCALE_ZARR
static int compress_chunk( const zfile_t *z, const zarray_t *a, const void *buf, const size_t nbytes, unsigned char **out )
{
  size_t cap = nbytes + BLOSC_MAX_OVERHEAD;
  int csize = -1;
  *out = (unsigned char*) malloc(cap);
  if ( *out != NULL && nbytes <= BLOSC_MAX_BUFFERSIZE )
    csize = blosc_compress_ctx(z->clevel, BLOSC_SHUFFLE, esize(a->dtype), nbytes, buf, *out, cap, "zstd", 0, 1);
  if ( csize <= 0 ) {
    fprintf(stderr, "Error: zarr: blosc compression of %s failed (%d, %zu bytes)\n", a->name, csize, nbytes);
    free(*out);
    *out = NULL;
  }
  return csize;
}
#endif

/* put the compressed chunk k (takes out) into its shard, which is written when complete */
static int insert_chunk( zfile_t *z, zarray_t *a, const size_t *k, unsigned char *out, const int csize )
{
  size_t ks[RANK_MAX], idx = 0;
  int d, ret = SUCCESS_CODE;
  zpend_t *p;
  for (d=0; d<a->ndims; d++) {
    size_t g = a->shard[d] / a->chunk[d];
    ks[d] = k[d] / g;
    idx = idx * g + k[d] % g;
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
    if ( p->n > 1 && shard_read(z, a, p) != SUCCESS_CODE ) ret = ERROR_CODE;
    p->next = a->pend;
    a->pend = p;
  }
  if ( p->data[idx] ) free(p->data[idx]); else p->nfill++;
  p->data[idx] = out;
  p->len[idx] = csize;
  if ( p->nfill == p->n ) {  /* complete */
    zpend_t **q;
    if ( shard_write(z, a, p) != SUCCESS_CODE ) ret = ERROR_CODE;
    for (q=&a->pend; *q != p; q=&(*q)->next);
    *q = p->next;
    pend_free(p);
  }
  return ret;
}

static int zjob_run( void *arg )
{
  zjob_t *j = (zjob_t*) arg;
  int ret = 0;
#ifdef SCALE_ZARR
  if ( j->kind == ZJ_FLUSH ) {
    if ( shard_flush(j->z) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
  } else {
    unsigned char *out;
    const int csize = compress_chunk(j->z, j->a, j->buf, j->nbytes, &out);
    if ( csize <= 0 || insert_chunk(j->z, j->a, j->k, out, csize) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
  }
#else
  ret = ZARR_JOB_ERROR;
#endif
  free(j->buf);
  free(j);
  return ret;
}

/* set while the output worker makes the chunks of a staged write: their jobs run at once */
static __thread int zarr_inline = 0;

static int run_job( zfile_t *z, zjob_t *j )
{
  if ( z->async && ! zarr_inline ) return file_aio_job_c(zjob_run, j, j->nbytes);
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

/* threads for a region of n chunks: SCALE_ZARR_THREADS, or the processors this process may run on (at most 64) */
static int thread_count( const size_t n )
{
  const char *env = getenv("SCALE_ZARR_THREADS");
#ifdef __linux__
  cpu_set_t set;
#endif
  int t = 1;
  if ( env != NULL ) t = atoi(env);
#ifdef __linux__
  else if ( sched_getaffinity(0, sizeof(set), &set) == 0 ) t = CPU_COUNT(&set);
#else
  else if ( sysconf(_SC_NPROCESSORS_ONLN) > 0 ) t = (int) sysconf(_SC_NPROCESSORS_ONLN);
#endif
  if ( t < 1 ) t = 1;  /* also a value of SCALE_ZARR_THREADS below 1 */
  if ( t > 64 ) t = 64;
  if ( (size_t)t > n ) t = n > 0 ? (int) n : 1;
  return t;
}

/* the chunks k0..k0+nk-1 of a region, the i-th in C order */
static void chunk_of( const int nd, const size_t *k0, const size_t *nk, size_t i, size_t *k )
{
  int d;
  for (d=nd-1; d>=0; d--) {
    k[d] = k0[d] + i % nk[d];
    i /= nk[d];
  }
}

typedef struct {
  const zfile_t *z;
  const zarray_t *a;
  const size_t *rs, *rc;
  const void *data;
  int sprec;
  size_t k0[RANK_MAX], nk[RANK_MAX], n, csz;
  unsigned char **out;    /* the compressed chunks first..last-1 of the batch */
  int *len;
  size_t first, last, next;
  int failed;
  pthread_mutex_t mutex;
} zcomp_t;

/* bytes of chunks in flight when chunks are compressed by threads (a scratch chunk of each thread and the
   compressed chunks of a batch until they are put into their shards) or decompressed by threads (a
   compressed and a decompressed chunk of each thread) */
#ifndef ZCOMP_BYTES
#define ZCOMP_BYTES ( (size_t)1 << 30 )
#endif
#ifndef BLOSC_MAX_OVERHEAD
#define BLOSC_MAX_OVERHEAD 16  /* as c-blosc 1.x (builds without it) */
#endif

#ifdef SCALE_ZARR
static void *compress_worker( void *arg )
{
  zcomp_t *c = (zcomp_t*) arg;
  const zarray_t *a = c->a;
  const int nd = a->ndims;
  void *buf = malloc(c->csz);
  for (;;) {
    size_t i, k[RANK_MAX], o[RANK_MAX], lo[RANK_MAX], hi[RANK_MAX];
    int part = 0, d;
    pthread_mutex_lock(&c->mutex);
    i = c->failed || buf == NULL ? c->last : c->next++;
    pthread_mutex_unlock(&c->mutex);
    if ( i >= c->last ) break;
    chunk_of(nd, c->k0, c->nk, i, k);
    for (d=0; d<nd; d++) {
      o[d]  = k[d] * a->chunk[d];
      lo[d] = o[d] > c->rs[d] ? o[d] : c->rs[d];
      hi[d] = o[d] + a->chunk[d] < c->rs[d] + c->rc[d] ? o[d] + a->chunk[d] : c->rs[d] + c->rc[d];
      if ( lo[d] > o[d] || hi[d] < o[d] + a->chunk[d] ) part = 1;
    }
    if ( part ) fill_elems(buf, a->dtype, a->fill, c->csz/esize(a->dtype));
    copy_box(buf, o, a->chunk, c->data, c->rs, c->rc, c->sprec, lo, hi, nd, a->dtype);
    c->len[i-c->first] = compress_chunk(c->z, a, buf, c->csz, &c->out[i-c->first]);
    if ( c->len[i-c->first] <= 0 ) {
      pthread_mutex_lock(&c->mutex);
      c->failed = 1;
      pthread_mutex_unlock(&c->mutex);
    }
  }
  if ( buf == NULL ) {
    pthread_mutex_lock(&c->mutex);
    c->failed = 1;
    pthread_mutex_unlock(&c->mutex);
  }
  free(buf);
  return NULL;
}
#endif

/* the chunks of an aligned region written synchronously, compressed by nt threads and put into
   their shards in the order of the sequential writes (the same bytes), in batches within ZCOMP_BYTES */
static int write_chunks_threads( zfile_t *z, zarray_t *a, const size_t *rs, const size_t *rc, const void *data,
                                 const int sprec, const size_t *k0, const size_t *k1, const size_t csz, const int nt )
{
#ifdef SCALE_ZARR
  zcomp_t c;
  pthread_t th[64];
  size_t i, nb;
  int d, t, nth, ret = SUCCESS_CODE;
  memset(&c, 0, sizeof(c));
  c.z = z;
  c.a = a;
  c.rs = rs;
  c.rc = rc;
  c.data = data;
  c.sprec = sprec;
  c.n = 1;
  for (d=0; d<a->ndims; d++) {
    c.k0[d] = k0[d];
    c.nk[d] = k1[d] - k0[d] + 1;
    c.n *= c.nk[d];
  }
  c.csz = csz;
  nb = ZCOMP_BYTES / ( csz + BLOSC_MAX_OVERHEAD ) - (size_t)nt;  /* at least nt (write_region_) */
  if ( nb > c.n ) nb = c.n;
  c.out = (unsigned char**) calloc(nb, sizeof(unsigned char*));
  c.len = (int*) calloc(nb, sizeof(int));
  if ( c.out == NULL || c.len == NULL ) {
    free(c.out);
    free(c.len);
    return ERROR_CODE;
  }
  pthread_mutex_init(&c.mutex, NULL);
  for (c.first=0; c.first<c.n && ! c.failed; c.first=c.last) {
    c.next = c.first;
    c.last = c.first + nb < c.n ? c.first + nb : c.n;
    nth = 1;
    for (t=1; t<nt; t++) if ( pthread_create(&th[nth], NULL, compress_worker, &c) == 0 ) nth++;
    compress_worker(&c);
    for (t=1; t<nth; t++) pthread_join(th[t], NULL);
    for (i=c.first; i<c.last; i++) {
      size_t k[RANK_MAX];
      if ( c.failed ) {
        free(c.out[i-c.first]);
      } else {
        chunk_of(a->ndims, c.k0, c.nk, i, k);
        if ( insert_chunk(z, a, k, c.out[i-c.first], c.len[i-c.first]) != SUCCESS_CODE ) ret = ERROR_CODE;
      }
      c.out[i-c.first] = NULL;
      c.len[i-c.first] = 0;
    }
  }
  pthread_mutex_destroy(&c.mutex);
  if ( c.failed ) ret = ERROR_CODE;
  free(c.out);
  free(c.len);
  return ret;
#else
  return ERROR_CODE;
#endif
}

/* write the region rs..rs+rc (C order, global) of array ia from data (C order, sprec as in put_elems);
   a write that covers parts of chunks is staged if allowed (stage_ok), otherwise it is an error */
/* check the region of a write to array ia and lengthen the growing dimensions; empty: nothing to
   write, aligned: the region covers whole chunks */
static int region_check( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, int *empty, int *aligned )
{
  const zarray_t *a = z->arrays[ia];
  size_t len;
  int d;
  *empty = 0;
  *aligned = 1;
  for (d=0; d<a->ndims; d++) {
    zdim_t *dm = &z->dims[a->dim[d]];
    if ( rc[d] == 0 ) {
      *empty = 1;
      return SUCCESS_CODE;
    }
    if ( dm->grow && rs[d] + rc[d] > dm->len ) dm->len = rs[d] + rc[d];
    len = dim_len(z, a->dim[d]);
    if ( rs[d] + rc[d] > len ) {
      fprintf(stderr, "Error: zarr: write of %s out of the array (dimension %d: %zu + %zu > %zu)\n",
              a->name, d, rs[d], rc[d], len);
      return ERROR_CODE;
    }
    if ( rs[d] % a->chunk[d] != 0 || ( rc[d] % a->chunk[d] != 0 && rs[d] + rc[d] != len ) ) *aligned = 0;
  }
  return SUCCESS_CODE;
}

static int write_chunks( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec );

static int write_region_( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec,
                          const int stage_ok )
{
  const zarray_t *a = z->arrays[ia];
  const int nd = a->ndims;
  int empty, aligned, d;

  if ( region_check(z, ia, rs, rc, &empty, &aligned) != SUCCESS_CODE ) return ERROR_CODE;
  if ( empty ) return SUCCESS_CODE;

  if ( ! aligned ) {
    if ( a->tdim >= 0 || ! stage_ok ) {
      fprintf(stderr, "Error: zarr: a write of %s does not cover whole chunks:", a->name);
      for (d=0; d<nd; d++) fprintf(stderr, " %s %zu+%zu (chunk %zu)", z->dims[a->dim[d]].name, rs[d], rc[d], a->chunk[d]);
      fprintf(stderr, "\n");
      return ERROR_CODE;
    }
    return stage(z, ia, rs, rc, data, sprec);
  }
  return write_chunks(z, ia, rs, rc, data, sprec);
}

/* the chunks of a region that covers whole chunks */
static int write_chunks( zfile_t *z, const int ia, const size_t *rs, const size_t *rc, const void *data, const int sprec )
{
  const zarray_t *a = z->arrays[ia];
  const int nd = a->ndims;
  const size_t es = esize(a->dtype);
  size_t k0[RANK_MAX], k1[RANK_MAX], k[RANK_MAX], csz = es, nck = 1;
  int d;

  for (d=0; d<nd; d++) {
    k0[d] = rs[d] / a->chunk[d];
    k1[d] = ( rs[d] + rc[d] - 1 ) / a->chunk[d];
    k[d] = k0[d];
    csz *= a->chunk[d];
    nck *= k1[d] - k0[d] + 1;
  }
  if ( ! z->async && nck >= 8 ) {  /* many chunks written now (restart files): compressed by threads */
    const size_t inflight = ZCOMP_BYTES / ( 2 * ( csz + BLOSC_MAX_OVERHEAD ) );  /* scratch + compressed */
    int nt = thread_count(nck);
    if ( (size_t)nt > inflight ) nt = (int) inflight;
    if ( nt > 1 ) return write_chunks_threads(z, z->arrays[ia], rs, rc, data, sprec, k0, k1, csz, nt);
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

/* every process sees the store that process 0 prepared (not node-local directories of the same name):
   process 0 writes a token there, the others read it back */
static int check_shared( const zfile_t *z )
{
  char path[ZPATH], token[64], got[64];
  int ok = 1, all = 0;
  FILE *fp;
  snprintf(path, ZPATH, "%s/.scale_create_token", z->path);
  memset(token, 0, sizeof(token));
  if ( z->rank == 0 ) {
    snprintf(token, sizeof(token), "%ld %ld", (long)getpid(), (long)time(NULL));
    fp = fopen(path, "w");
    if ( fp == NULL || fputs(token, fp) < 0 ) ok = 0;
    if ( fp ) fclose(fp);
  }
  MPI_Bcast(token, sizeof(token), MPI_CHAR, 0, z->comm);
  MPI_Barrier(z->comm);
  if ( ok && z->rank != 0 ) {
    memset(got, 0, sizeof(got));
    fp = fopen(path, "r");
    if ( fp == NULL || fgets(got, sizeof(got), fp) == NULL || strcmp(got, token) != 0 ) ok = 0;
    if ( fp ) fclose(fp);
  }
  MPI_Allreduce(&ok, &all, 1, MPI_INT, MPI_LAND, z->comm);
  if ( z->rank == 0 ) remove(path);
  if ( ! all ) {
    if ( ! ok ) fprintf(stderr, "Error: zarr: %s is not the store of process 0 (a directory on node-local storage?); "
                                "a store needs a directory shared by all processes\n", z->path);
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
  if ( err == SUCCESS_CODE ) err = check_shared(z);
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

/* the region of a write of array vid at time t_end (a new record when t_end is later than the last) */
static int region_of( zfile_t *z, const int vid, const double t_start, const double t_end, const int ndims,
                      const int precision, const int *start, const int *count, size_t *rs, size_t *rc )
{
  zarray_t *a;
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
  return SUCCESS_CODE;
}

int zarr_write_data( zfile_t *z, const int vid, const void *var, const double t_start,
                     const double t_end, const int ndims, const int precision,
                     const int *start, const int *count )
{
  size_t rs[RANK_MAX], rc[RANK_MAX];
  if ( region_of(z, vid, t_start, t_end, ndims, precision, start, count, rs, rc) != SUCCESS_CODE ) return ERROR_CODE;
  return write_region(z, vid, rs, rc, var, precision);
}

/* a write of staged data: the record and the region are taken now; the chunks are made when the
   data are valid, by the output worker with "zarr:async=1" (their compression in the same job) */
typedef struct {
  zfile_t *z;
  int ia, sprec;
  size_t rs[RANK_MAX], rc[RANK_MAX];
  file_staged_t *s;
} zstaged_t;

static int zstaged_run( void *arg )
{
  zstaged_t *w = (zstaged_t*) arg;
  int ret = 0;
  if ( w->s->ready(w->s) != 0 ) {
    ret = FILE_STAGED_ERROR;
  } else {
    zarr_inline = 1;
    if ( write_chunks(w->z, w->ia, w->rs, w->rc, w->s->data, w->sprec) != SUCCESS_CODE ) ret = ZARR_JOB_ERROR;
    zarr_inline = 0;
  }
  w->s->release(w->s);
  free(w);
  return ret;
}

int zarr_write_staged( zfile_t *z, const int vid, file_staged_t *staged, const double t_start,
                       const double t_end, const int ndims, const int precision,
                       const int *start, const int *count )
{
  zstaged_t *w;
  size_t bytes = (size_t)precision;
  int empty, aligned, d, ret;
  w = (zstaged_t*) calloc(1, sizeof(zstaged_t));
  w->z = z;
  w->ia = vid;
  w->sprec = precision;
  w->s = staged;
  if ( region_of(z, vid, t_start, t_end, ndims, precision, start, count, w->rs, w->rc) != SUCCESS_CODE
       || region_check(z, vid, w->rs, w->rc, &empty, &aligned) != SUCCESS_CODE ) {
    staged->release(staged);
    free(w);
    return ERROR_CODE;
  }
  if ( empty ) {
    staged->release(staged);
    free(w);
    return SUCCESS_CODE;
  }
  if ( ! aligned ) {
    fprintf(stderr, "Error: zarr: a staged write of %s does not cover whole chunks\n", z->arrays[vid]->name);
    staged->release(staged);
    free(w);
    return ERROR_CODE;
  }
  for (d=0; d<z->arrays[vid]->ndims; d++) bytes *= w->rc[d];
  if ( z->async ) return file_aio_job_c(zstaged_run, w, bytes);
  ret = zstaged_run(w);
  return ret == 0 ? SUCCESS_CODE : ERROR_CODE;
}

int zarr_flush( zfile_t *z )
{
  if ( z->readonly ) return SUCCESS_CODE;
  if ( z->nflush++ == 0 ) {  /* the axes and coordinates are written before the first flush */
    if ( gather_stage(z) != SUCCESS_CODE ) return ERROR_CODE;
  }
  if ( write_meta(z, 0) != SUCCESS_CODE ) return ERROR_CODE;
  return put_flush(z);
}

static void jv_free( struct jv *j );

int zarr_close( zfile_t *z, const int abort )
{
  int ret = SUCCESS_CODE, i;
  if ( z->readonly ) {
    for (i=0; i<z->narrays; i++) {
      jv_free(z->arrays[i]->meta);
      free(z->arrays[i]);
    }
    jv_free(z->gmeta);
    free(z);
    return SUCCESS_CODE;
  }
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

/* ------------------------------------------------------------------ reading: JSON documents */

typedef struct jv {
  char t;                  /* 'o' object, 'a' array, 's' string, 'n' number, 'b' boolean, 'z' null */
  char *s;                 /* string; the text of a number */
  int b;                   /* boolean */
  int n;                   /* members of an object or an array */
  char **keys;             /* object */
  struct jv **v;
} jv_t;

static void jv_free( jv_t *j )
{
  int i;
  if ( j == NULL ) return;
  for (i=0; i<j->n; i++) {
    if ( j->keys ) free(j->keys[i]);
    jv_free(j->v[i]);
  }
  free(j->keys);
  free(j->v);
  free(j->s);
  free(j);
}

static void jskip( const char **p )
{
  while ( **p == ' ' || **p == '\n' || **p == '\r' || **p == '\t' ) (*p)++;
}

static int hexval( const int c )
{
  if ( c >= '0' && c <= '9' ) return c - '0';
  if ( c >= 'a' && c <= 'f' ) return c - 'a' + 10;
  if ( c >= 'A' && c <= 'F' ) return c - 'A' + 10;
  return -1;
}

/* a string at the opening quote; \uXXXX of the basic plane as UTF-8 */
static char *jstring( const char **p )
{
  const char *q = *p + 1;
  size_t cap = 32, n = 0;
  char *s = (char*) malloc(cap);
  while ( *q && *q != '"' ) {
    unsigned int c = (unsigned char) *q++;
    if ( n + 4 >= cap ) {
      cap *= 2;
      s = (char*) realloc(s, cap);
    }
    if ( c == '\\' ) {
      c = (unsigned char) *q++;
      switch ( c ) {
      case 'b': s[n++] = '\b'; break;
      case 'f': s[n++] = '\f'; break;
      case 'n': s[n++] = '\n'; break;
      case 'r': s[n++] = '\r'; break;
      case 't': s[n++] = '\t'; break;
      case 'u': {
        unsigned int u = 0;
        int k;
        for (k=0; k<4; k++) {
          int h = hexval(q[k]);
          if ( h < 0 ) {
            free(s);
            return NULL;
          }
          u = u * 16 + h;
        }
        q += 4;
        if ( u < 0x80 ) {
          s[n++] = (char) u;
        } else if ( u < 0x800 ) {
          s[n++] = (char) ( 0xC0 | ( u >> 6 ) );
          s[n++] = (char) ( 0x80 | ( u & 0x3F ) );
        } else {
          s[n++] = (char) ( 0xE0 | ( u >> 12 ) );
          s[n++] = (char) ( 0x80 | ( ( u >> 6 ) & 0x3F ) );
          s[n++] = (char) ( 0x80 | ( u & 0x3F ) );
        }
        break;
      }
      case '\0':
        free(s);
        return NULL;
      default:  /* '"', '\\', '/' */
        s[n++] = (char) c;
      }
    } else {
      s[n++] = (char) c;
    }
  }
  if ( *q != '"' ) {
    free(s);
    return NULL;
  }
  s[n] = '\0';
  *p = q + 1;
  return s;
}

static jv_t *jvalue( const char **p, const int depth )
{
  jv_t *j;
  if ( depth > 64 ) return NULL;
  jskip(p);
  j = (jv_t*) calloc(1, sizeof(jv_t));
  if ( **p == '{' || **p == '[' ) {
    const int obj = ( **p == '{' );
    const char close = obj ? '}' : ']';
    j->t = obj ? 'o' : 'a';
    (*p)++;
    jskip(p);
    if ( **p == close ) {
      (*p)++;
      return j;
    }
    for (;;) {
      char *key = NULL;
      jv_t *v;
      jskip(p);
      if ( obj ) {
        if ( **p != '"' || ( key = jstring(p) ) == NULL ) break;
        jskip(p);
        if ( **p != ':' ) {
          free(key);
          break;
        }
        (*p)++;
      }
      v = jvalue(p, depth+1);
      if ( v == NULL ) {
        free(key);
        break;
      }
      j->v = (jv_t**) realloc(j->v, sizeof(jv_t*)*(j->n+1));
      if ( obj ) {
        j->keys = (char**) realloc(j->keys, sizeof(char*)*(j->n+1));
        j->keys[j->n] = key;
      }
      j->v[j->n++] = v;
      jskip(p);
      if ( **p == ',' ) {
        (*p)++;
        continue;
      }
      if ( **p == close ) {
        (*p)++;
        return j;
      }
      break;
    }
  } else if ( **p == '"' ) {
    j->t = 's';
    if ( ( j->s = jstring(p) ) != NULL ) return j;
  } else if ( strncmp(*p, "true", 4) == 0 ) {
    j->t = 'b';
    j->b = 1;
    *p += 4;
    return j;
  } else if ( strncmp(*p, "false", 5) == 0 ) {
    j->t = 'b';
    *p += 5;
    return j;
  } else if ( strncmp(*p, "null", 4) == 0 ) {
    j->t = 'z';
    *p += 4;
    return j;
  } else {
    const char *q = *p;
    while ( *q && strchr("+-0123456789.eE", *q) ) q++;
    if ( q > *p ) {
      j->t = 'n';
      j->s = strndup(*p, q - *p);
      *p = q;
      return j;
    }
  }
  jv_free(j);
  return NULL;
}

/* the document of a file; NULL if there is none (*missing set) or it cannot be parsed */
static jv_t *jv_read( const char *path, int *missing )
{
  FILE *fp = fopen(path, "rb");
  long size;
  char *buf;
  const char *p;
  jv_t *j;
  *missing = ( fp == NULL );
  if ( fp == NULL ) return NULL;
  fseek(fp, 0, SEEK_END);
  size = ftell(fp);
  fseek(fp, 0, SEEK_SET);
  buf = (char*) malloc(size+1);
  if ( fread(buf, 1, size, fp) != (size_t)size ) {
    fclose(fp);
    free(buf);
    fprintf(stderr, "Error: zarr: cannot read %s\n", path);
    return NULL;
  }
  fclose(fp);
  buf[size] = '\0';
  p = buf;
  j = jvalue(&p, 0);
  if ( j ) jskip(&p);
  if ( j == NULL || *p != '\0' ) {
    jv_free(j);
    j = NULL;
    fprintf(stderr, "Error: zarr: cannot parse %s\n", path);
  }
  free(buf);
  return j;
}

static const jv_t *jv_get( const jv_t *o, const char *key )
{
  int i;
  if ( o == NULL || o->t != 'o' ) return NULL;
  for (i=0; i<o->n; i++) if ( strcmp(o->keys[i], key) == 0 ) return o->v[i];
  return NULL;
}

static const char *jv_str( const jv_t *j )
{
  return j && j->t == 's' ? j->s : NULL;
}

/* lengths of a JSON array of non-negative integers; the number of members, or -1 */
static int jv_sizes( const jv_t *j, size_t *v, const int max )
{
  int i;
  if ( j == NULL || j->t != 'a' || j->n > max ) return -1;
  for (i=0; i<j->n; i++) {
    if ( j->v[i]->t != 'n' || j->v[i]->s[0] == '-' ) return -1;
    v[i] = (size_t) strtoull(j->v[i]->s, NULL, 10);
  }
  return j->n;
}

/* ------------------------------------------------------------------ reading: arrays */

static int dtype_of( const char *s )
{
  if ( s == NULL ) return -1;
  if ( strcmp(s, "float32") == 0 ) return File_REAL4;
  if ( strcmp(s, "float64") == 0 ) return File_REAL8;
  if ( strcmp(s, "int16")   == 0 ) return File_INTEGER2;
  if ( strcmp(s, "int32")   == 0 ) return File_INTEGER4;
  if ( strcmp(s, "int64")   == 0 ) return File_INTEGER8;
  if ( strcmp(s, "int8")    == 0 ) return File_INTEGER1;
  return -1;
}

static int fill_of( const jv_t *j, const int dtype, double *fill )
{
  const char *s;
  *fill = 0.0;
  if ( j == NULL || j->t == 'z' ) return SUCCESS_CODE;
  if ( j->t == 'n' ) {
    *fill = strtod(j->s, NULL);
    return SUCCESS_CODE;
  }
  s = jv_str(j);
  if ( s == NULL ) return ERROR_CODE;
  if ( strcmp(s, "NaN") == 0 )       *fill = NAN;
  else if ( strcmp(s, "Infinity") == 0 )  *fill = INFINITY;
  else if ( strcmp(s, "-Infinity") == 0 ) *fill = -INFINITY;
  else if ( strncmp(s, "0x", 2) == 0 ) {  /* the bits of the value */
    uint64_t u = strtoull(s+2, NULL, 16);
    if ( dtype == File_REAL4 ) {
      uint32_t w = (uint32_t) u;
      float f;
      memcpy(&f, &w, 4);
      *fill = f;
    } else if ( dtype == File_REAL8 ) {
      memcpy(fill, &u, 8);
    } else return ERROR_CODE;
  } else return ERROR_CODE;
  return SUCCESS_CODE;
}

/* the inner codecs: bytes (little endian), and blosc or none */
static int read_codecs( const jv_t *c, zarray_t *a, const char *path )
{
  int i;
  if ( c == NULL || c->t != 'a' || c->n < 1 ) goto bad;
  for (i=0; i<c->n; i++) {
    const char *name = jv_str(jv_get(c->v[i], "name"));
    if ( name == NULL ) goto bad;
    if ( i == 0 ) {
      const char *endian = jv_str(jv_get(jv_get(c->v[i], "configuration"), "endian"));
      if ( strcmp(name, "bytes") != 0 || ( endian && strcmp(endian, "little") != 0 ) ) goto bad;
    } else if ( i == 1 && strcmp(name, "blosc") == 0 ) {
      a->rd_blosc = 1;
    } else goto bad;
  }
  return SUCCESS_CODE;
 bad:
  fprintf(stderr, "Error: zarr: %s: codecs other than bytes (little endian) and blosc are not supported\n", path);
  return ERROR_CODE;
}

/* the metadata of the array in the directory name of the store; ERROR_CODE, or SUCCESS_CODE also
   when the directory is no array (*found = 0) */
static int load_array( zfile_t *z, const char *name, int *found )
{
  char path[ZPATH];
  jv_t *m;
  const jv_t *x;
  zarray_t *a;
  int nd, d, missing;
  *found = 0;
  if ( strlen(name) > File_HSHORT ) return SUCCESS_CODE;
  snprintf(path, ZPATH, "%s/%s/zarr.json", z->path, name);
  m = jv_read(path, &missing);
  if ( m == NULL ) return missing ? SUCCESS_CODE : ERROR_CODE;
  if ( jv_str(jv_get(m, "node_type")) == NULL || strcmp(jv_str(jv_get(m, "node_type")), "array") != 0 ) {
    jv_free(m);
    return SUCCESS_CODE;
  }
  if ( z->narrays >= ZMAX_ARRAYS ) {
    jv_free(m);
    fprintf(stderr, "Error: zarr: too many arrays in %s\n", z->path);
    return ERROR_CODE;
  }
  a = (zarray_t*) calloc(1, sizeof(zarray_t));
  strcpy(a->name, name);
  a->meta = m;
  a->tdim = -1;
  a->dtype = dtype_of(jv_str(jv_get(m, "data_type")));
  nd = jv_sizes(jv_get(m, "shape"), a->meta_shape, RANK_MAX);
  if ( a->dtype < 0 || nd < 0 ) {
    fprintf(stderr, "Error: zarr: %s: unsupported data type or shape\n", path);
    goto fail;
  }
  a->ndims = nd;
  if ( jv_sizes(jv_get(jv_get(jv_get(m, "chunk_grid"), "configuration"), "chunk_shape"), a->shard, RANK_MAX) != nd ) {
    fprintf(stderr, "Error: zarr: %s: no regular chunk grid\n", path);
    goto fail;
  }
  for (d=0; d<nd; d++) {
    if ( a->shard[d] == 0 ) {
      fprintf(stderr, "Error: zarr: %s: chunk length 0\n", path);
      goto fail;
    }
  }
  x = jv_get(m, "chunk_key_encoding");
  if ( x && ( jv_str(jv_get(x, "name")) == NULL || strcmp(jv_str(jv_get(x, "name")), "default") != 0
              || ( jv_get(jv_get(x, "configuration"), "separator")
                   && ( jv_str(jv_get(jv_get(x, "configuration"), "separator")) == NULL
                        || strcmp(jv_str(jv_get(jv_get(x, "configuration"), "separator")), "/") != 0 ) ) ) ) {
    fprintf(stderr, "Error: zarr: %s: only the default chunk key encoding with separator / is supported\n", path);
    goto fail;
  }
  if ( fill_of(jv_get(m, "fill_value"), a->dtype, &a->fill) != SUCCESS_CODE ) {
    fprintf(stderr, "Error: zarr: %s: unsupported fill value\n", path);
    goto fail;
  }
  x = jv_get(m, "codecs");
  if ( x && x->t == 'a' && x->n == 1 && jv_str(jv_get(x->v[0], "name"))
       && strcmp(jv_str(jv_get(x->v[0], "name")), "sharding_indexed") == 0 ) {
    const jv_t *c = jv_get(x->v[0], "configuration"), *ic = jv_get(c, "index_codecs");
    const char *loc = jv_str(jv_get(c, "index_location"));
    a->rd_sharded = 1;
    if ( jv_sizes(jv_get(c, "chunk_shape"), a->chunk, RANK_MAX) != nd ) {
      fprintf(stderr, "Error: zarr: %s: no chunk shape in the sharding codec\n", path);
      goto fail;
    }
    for (d=0; d<nd; d++) {
      if ( a->chunk[d] == 0 || a->shard[d] % a->chunk[d] != 0 ) {
        fprintf(stderr, "Error: zarr: %s: shard is not a multiple of the chunk\n", path);
        goto fail;
      }
    }
    if ( read_codecs(jv_get(c, "codecs"), a, path) != SUCCESS_CODE ) goto fail;
    if ( ic == NULL || ic->t != 'a' || ic->n < 1 || ic->n > 2
         || strcmp(jv_str(jv_get(ic->v[0], "name")) ? jv_str(jv_get(ic->v[0], "name")) : "", "bytes") != 0
         || ( ic->n == 2 && strcmp(jv_str(jv_get(ic->v[1], "name")) ? jv_str(jv_get(ic->v[1], "name")) : "", "crc32c") != 0 ) ) {
      fprintf(stderr, "Error: zarr: %s: shard index codecs other than bytes and crc32c are not supported\n", path);
      goto fail;
    }
    a->rd_crc = ( ic->n == 2 );
    a->rd_index_start = ( loc && strcmp(loc, "start") == 0 );
  } else {
    for (d=0; d<nd; d++) a->chunk[d] = a->shard[d];
    if ( read_codecs(x, a, path) != SUCCESS_CODE ) goto fail;
  }
  {  /* a chunk must fit in memory */
    size_t bytes = esize(a->dtype);
    for (d=0; d<nd; d++) {
      if ( a->chunk[d] == 0 || a->chunk[d] > ( (size_t)1 << 40 ) / bytes ) {
        fprintf(stderr, "Error: zarr: %s: chunk too large or empty\n", path);
        goto fail;
      }
      bytes *= a->chunk[d];
    }
  }
  x = jv_get(m, "dimension_names");
  for (d=0; d<nd; d++) {
    char dn[File_HSHORT+1];
    int id;
    const char *s = ( x && x->t == 'a' && x->n == nd ) ? jv_str(x->v[d]) : NULL;
    if ( s == NULL || strlen(s) > File_HSHORT ) {
      fprintf(stderr, "Error: zarr: %s: no dimension names\n", path);
      goto fail;
    }
    strcpy(dn, s);
    id = find_dim(z, dn);
    if ( id < 0 ) {
      id = new_dim(z, dn, a->meta_shape[d], -1);
      if ( id < 0 ) goto fail;
    } else if ( z->dims[id].len != a->meta_shape[d] ) {
      fprintf(stderr, "Error: zarr: dimension %s has the lengths %zu and %zu in %s\n",
              dn, z->dims[id].len, a->meta_shape[d], z->path);
      goto fail;
    }
    a->dim[d] = id;
  }
  z->arrays[z->narrays++] = a;
  *found = 1;
  return SUCCESS_CODE;
 fail:
  jv_free(m);
  free(a);
  return ERROR_CODE;
}

static int cmp_names( const void *x, const void *y )
{
  return strcmp(*(char* const*)x, *(char* const*)y);
}

/* open a store for reading by this process: the group and the metadata of all its arrays */
int zarr_open( zfile_t **zp, const char *fname )
{
  zfile_t *z;
  DIR *dir;
  struct dirent *e;
  char path[ZPATH], **names = NULL;
  size_t len = strlen(fname);
  int n = 0, i, missing, found, ret = SUCCESS_CODE;
  const char *nt;
#ifndef SCALE_ZARR
  fprintf(stderr, "Error: reading the Zarr store %s.zarr, but SCALE was built without Zarr support (SCALE_BLOSC)\n", fname);
  return ERROR_CODE;
#endif
  if ( len + 6 > File_HLONG ) return ERROR_CODE;
  z = (zfile_t*) calloc(1, sizeof(zfile_t));
  strcpy(z->path, fname);
  if ( len < 5 || strcmp(fname+len-5, ".zarr") != 0 ) strcat(z->path, ".zarr");
  z->readonly = 1;
  z->comm = MPI_COMM_NULL;
  z->size = 1;
  crc32c_init();
  snprintf(path, ZPATH, "%s/zarr.json", z->path);
  z->gmeta = jv_read(path, &missing);
  nt = jv_str(jv_get(z->gmeta, "node_type"));
  if ( z->gmeta == NULL || nt == NULL || strcmp(nt, "group") != 0 ) {
    if ( z->gmeta ) fprintf(stderr, "Error: zarr: %s is not a group\n", path);
    else if ( missing ) fprintf(stderr, "Error: zarr: no store %s\n", z->path);
    jv_free(z->gmeta);
    free(z);
    return ERROR_CODE;
  }
  dir = opendir(z->path);
  if ( dir == NULL ) {
    fprintf(stderr, "Error: zarr: cannot list %s: %s\n", z->path, strerror(errno));
    jv_free(z->gmeta);
    free(z);
    return ERROR_CODE;
  }
  while ( ( e = readdir(dir) ) != NULL ) {
    if ( e->d_name[0] == '.' || strcmp(e->d_name, "zarr.json") == 0 ) continue;
    names = (char**) realloc(names, sizeof(char*)*(n+1));
    names[n++] = strdup(e->d_name);
  }
  closedir(dir);
  qsort(names, n, sizeof(char*), cmp_names);
  for (i=0; i<n; i++) {
    if ( ret == SUCCESS_CODE && load_array(z, names[i], &found) != SUCCESS_CODE ) ret = ERROR_CODE;
    free(names[i]);
  }
  free(names);
  if ( ret != SUCCESS_CODE ) {
    zarr_close(z, 1);
    return ERROR_CODE;
  }
  *zp = z;
  return SUCCESS_CODE;
}

/* n elements of the stored type dtype to the output (oprec 8: double, 4: float, 0: the stored type) */
static void get_elems( void *dst, const int oprec, const void *src, const int dtype, const size_t n )
{
  size_t i;
  if ( oprec == 0 || ( oprec == 8 && dtype == File_REAL8 ) || ( oprec == 4 && dtype == File_REAL4 ) ) {
    memcpy(dst, src, n*esize(dtype));
    return;
  }
#define GET_ELEMS_(T) {                                                           \
    const T *s_ = (const T*) src;                                                 \
    if ( oprec == 8 ) { double *d_ = (double*) dst; for (i=0; i<n; i++) d_[i] = (double) s_[i]; } \
    else              { float  *d_ = (float*)  dst; for (i=0; i<n; i++) d_[i] = (float)  s_[i]; } \
  }
  switch ( dtype ) {
  case File_REAL4:    GET_ELEMS_(float)   break;
  case File_REAL8:    GET_ELEMS_(double)  break;
  case File_INTEGER2: GET_ELEMS_(int16_t) break;
  case File_INTEGER4: GET_ELEMS_(int32_t) break;
  case File_INTEGER8: GET_ELEMS_(int64_t) break;
  case File_INTEGER1: GET_ELEMS_(int8_t)  break;
  }
#undef GET_ELEMS_
}

/* copy the box lo..hi (global indices) of a chunk (origin so, shape ss) into the region dst
   (origin dor, shape ds, output oprec as in get_elems) */
static void read_box( void *dst, const size_t *dor, const size_t *ds, const int oprec,
                      const void *src, const size_t *so, const size_t *ss, const zarray_t *a,
                      const size_t *lo, const size_t *hi )
{
  const int nd = a->ndims;
  const size_t es = esize(a->dtype), oes = oprec ? (size_t)oprec : es;
  size_t idx[RANK_MAX], run = 1;
  int d;
  for (d=0; d<nd; d++) {
    if ( hi[d] <= lo[d] ) return;
    idx[d] = lo[d];
  }
  if ( nd > 0 ) run = hi[nd-1] - lo[nd-1];
  for (;;) {
    size_t doff = 0, soff = 0;
    for (d=0; d<nd; d++) {
      doff = doff * ds[d] + ( idx[d] - dor[d] );
      soff = soff * ss[d] + ( idx[d] - so[d] );
    }
    get_elems((char*)dst + doff*oes, oprec, (const char*)src + soff*es, a->dtype, run);
    for (d=nd-2; d>=0; d--) {
      if ( ++idx[d] < hi[d] ) break;
      idx[d] = lo[d];
    }
    if ( d < 0 ) break;
  }
}

static int pread_all( const int fd, void *buf, const size_t n, const off_t off )
{
  size_t done = 0;
  while ( done < n ) {
    ssize_t r = pread(fd, (char*)buf + done, n - done, off + done);
    if ( r <= 0 ) return ERROR_CODE;
    done += r;
  }
  return SUCCESS_CODE;
}

typedef struct {
  const zarray_t *a;
  const size_t *ks, *rs, *rc;
  void *out;
  int oprec;
  size_t cbytes;
  int fd;                  /* the shard file, or -1 (the fill value) */
  const uint64_t *idx;     /* its index (sharded) */
  uint64_t fsize;
  const char *path;
  size_t kc0[RANK_MAX], nk[RANK_MAX], gs[RANK_MAX], n;  /* chunks of the region in the shard; chunks per shard */
  size_t next;
  int failed;
  pthread_mutex_t mutex;
} zread_t;

/* the i-th chunk of the region in the shard: read, decompressed and copied into the region */
static int read_chunk( const zread_t *r, const size_t i, unsigned char **zbuf, size_t *zcap, unsigned char *cbuf )
{
  const zarray_t *a = r->a;
  const int nd = a->ndims;
  size_t kc[RANK_MAX], co[RANK_MAX], lo[RANK_MAX], hi[RANK_MAX], ci = 0;
  int d;
  chunk_of(nd, r->kc0, r->nk, i, kc);
  for (d=0; d<nd; d++) {
    ci = ci * r->gs[d] + kc[d];
    co[d] = r->ks[d] * a->shard[d] + kc[d] * a->chunk[d];
    lo[d] = r->rs[d] > co[d] ? r->rs[d] : co[d];
    hi[d] = r->rs[d] + r->rc[d] < co[d] + a->chunk[d] ? r->rs[d] + r->rc[d] : co[d] + a->chunk[d];
  }
  /* the data of a restart or initial file: a missing shard or chunk is an incomplete store */
  if ( r->fd < 0 ) {
    fprintf(stderr, "Error: zarr: no shard %s (an incomplete store?)\n", r->path);
    return ERROR_CODE;
  }
  {
    uint64_t off = 0, len = r->fsize;
    if ( a->rd_sharded ) {
      off = r->idx[2*ci];
      len = r->idx[2*ci+1];
    }
    if ( off == UINT64_MAX ) {
      fprintf(stderr, "Error: zarr: chunk %zu of %s is missing (an incomplete store?)\n", ci, r->path);
      return ERROR_CODE;
    }
    if ( off > r->fsize || len > r->fsize - off ) {
      fprintf(stderr, "Error: zarr: chunk %zu of %s lies beyond the file\n", ci, r->path);
      return ERROR_CODE;
    }
    if ( len > *zcap ) {
      *zcap = len;
      *zbuf = (unsigned char*) realloc(*zbuf, *zcap);
    }
    if ( *zbuf == NULL || pread_all(r->fd, *zbuf, len, off) != SUCCESS_CODE ) {
      fprintf(stderr, "Error: zarr: cannot read chunk %zu of %s\n", ci, r->path);
      return ERROR_CODE;
    }
    if ( a->rd_blosc ) {
#ifdef SCALE_ZARR
      size_t nbytes, cb, bs;
      if ( len < BLOSC_MIN_HEADER_LENGTH ) {
        fprintf(stderr, "Error: zarr: chunk %zu of %s is too short\n", ci, r->path);
        return ERROR_CODE;
      }
      blosc_cbuffer_sizes(*zbuf, &nbytes, &cb, &bs);
      if ( nbytes != r->cbytes || cb != len || blosc_decompress_ctx(*zbuf, cbuf, r->cbytes, 1) != (int)r->cbytes ) {
        fprintf(stderr, "Error: zarr: cannot decompress chunk %zu of %s\n", ci, r->path);
        return ERROR_CODE;
      }
#endif
    } else {
      if ( len != r->cbytes ) {
        fprintf(stderr, "Error: zarr: chunk %zu of %s has %zu bytes, not %zu\n", ci, r->path, (size_t)len, r->cbytes);
        return ERROR_CODE;
      }
      memcpy(cbuf, *zbuf, r->cbytes);
    }
  }
  read_box(r->out, r->rs, r->rc, r->oprec, cbuf, co, a->chunk, a, lo, hi);
  return SUCCESS_CODE;
}

static void *read_worker( void *arg )
{
  zread_t *r = (zread_t*) arg;
  unsigned char *zbuf = NULL, *cbuf = (unsigned char*) malloc(r->cbytes > 0 ? r->cbytes : 1);
  size_t zcap = 0;
  for (;;) {
    size_t i;
    pthread_mutex_lock(&r->mutex);
    i = r->failed || cbuf == NULL ? r->n : r->next++;
    pthread_mutex_unlock(&r->mutex);
    if ( i >= r->n ) break;
    if ( read_chunk(r, i, &zbuf, &zcap, cbuf) != SUCCESS_CODE ) {
      pthread_mutex_lock(&r->mutex);
      r->failed = 1;
      pthread_mutex_unlock(&r->mutex);
    }
  }
  if ( cbuf == NULL ) {
    pthread_mutex_lock(&r->mutex);
    r->failed = 1;
    pthread_mutex_unlock(&r->mutex);
  }
  free(zbuf);
  free(cbuf);
  return NULL;
}

/* the part of the region rs, rc (C order) in the shard ks; many chunks are read by threads */
static int read_shard( const zfile_t *z, const zarray_t *a, const size_t *ks, const size_t *rs, const size_t *rc,
                       void *out, const int oprec, const size_t cbytes )
{
  char path[ZPATH];
  const int nd = a->ndims;
  size_t nper = 1;
  struct stat st;
  zread_t r;
  pthread_t th[64];
  int d, t, nt, nth = 1;
  memset(&r, 0, sizeof(r));
  r.a = a;
  r.ks = ks;
  r.rs = rs;
  r.rc = rc;
  r.out = out;
  r.oprec = oprec;
  r.cbytes = cbytes;
  r.path = path;
  r.n = 1;
  for (d=0; d<nd; d++) {
    const size_t s0 = ks[d] * a->shard[d];
    const size_t r0 = rs[d] > s0 ? rs[d] : s0;
    const size_t r1 = rs[d] + rc[d] < s0 + a->shard[d] ? rs[d] + rc[d] : s0 + a->shard[d];
    r.gs[d] = a->shard[d] / a->chunk[d];
    if ( r.gs[d] > ( (size_t)1 << 40 ) / nper ) {  /* the index (16 bytes per chunk) must fit in memory */
      fprintf(stderr, "Error: zarr: too many chunks in a shard of %s\n", a->name);
      return ERROR_CODE;
    }
    nper *= r.gs[d];
    r.kc0[d] = ( r0 - s0 ) / a->chunk[d];
    r.nk[d] = ( r1 - 1 - s0 ) / a->chunk[d] - r.kc0[d] + 1;
    r.n *= r.nk[d];
  }
  shard_path(z, a, ks, path);
  r.fd = open(path, O_RDONLY);
  if ( r.fd < 0 && errno != ENOENT ) {
    fprintf(stderr, "Error: zarr: cannot open %s: %s\n", path, strerror(errno));
    return ERROR_CODE;
  }
  if ( r.fd >= 0 ) {
    if ( fstat(r.fd, &st) != 0 ) {
      close(r.fd);
      fprintf(stderr, "Error: zarr: cannot stat %s\n", path);
      return ERROR_CODE;
    }
    r.fsize = st.st_size;
    if ( a->rd_sharded ) {  /* the index: offset, length per chunk */
      const size_t ilen = nper*16 + ( a->rd_crc ? 4 : 0 );
      unsigned char *ib;
      if ( (size_t)st.st_size < ilen ) {
        close(r.fd);
        fprintf(stderr, "Error: zarr: broken shard %s\n", path);
        return ERROR_CODE;
      }
      ib = (unsigned char*) malloc(ilen);
      if ( pread_all(r.fd, ib, ilen, a->rd_index_start ? 0 : st.st_size - ilen) != SUCCESS_CODE ) {
        free(ib);
        close(r.fd);
        fprintf(stderr, "Error: zarr: cannot read the index of %s\n", path);
        return ERROR_CODE;
      }
      if ( a->rd_crc ) {
        uint32_t crc;
        memcpy(&crc, ib + nper*16, 4);
        if ( crc != crc32c(ib, nper*16) ) {
          free(ib);
          close(r.fd);
          fprintf(stderr, "Error: zarr: shard index of %s does not match its crc32c\n", path);
          return ERROR_CODE;
        }
      }
      r.idx = (const uint64_t*) ib;
    }
  }
  nt = r.n >= 8 ? thread_count(r.n) : 1;
  if ( (size_t)nt > ZCOMP_BYTES / ( 2 * ( cbytes + BLOSC_MAX_OVERHEAD ) ) )  /* compressed + decompressed */
    nt = (int) ( ZCOMP_BYTES / ( 2 * ( cbytes + BLOSC_MAX_OVERHEAD ) ) );
  if ( nt < 1 ) nt = 1;
  pthread_mutex_init(&r.mutex, NULL);
  for (t=1; t<nt; t++) if ( pthread_create(&th[nth], NULL, read_worker, &r) == 0 ) nth++;
  read_worker(&r);
  for (t=1; t<nth; t++) pthread_join(th[t], NULL);
  pthread_mutex_destroy(&r.mutex);
  free((void*)r.idx);
  if ( r.fd >= 0 ) close(r.fd);
  return r.failed ? ERROR_CODE : SUCCESS_CODE;
}

/* the region rs, rc (C order) of an array into out (oprec as in get_elems) */
static int read_region( const zfile_t *z, const zarray_t *a, const size_t *rs, const size_t *rc,
                        void *out, const int oprec )
{
  const int nd = a->ndims;
  size_t ks0[RANK_MAX], ks1[RANK_MAX], ks[RANK_MAX], cbytes = esize(a->dtype);
  int d, ret = SUCCESS_CODE;
  for (d=0; d<nd; d++) {
    if ( rc[d] == 0 ) return SUCCESS_CODE;
    if ( rs[d] + rc[d] > a->meta_shape[d] ) {
      fprintf(stderr, "Error: zarr: region %zu+%zu of %s exceeds the length %zu of dimension %d\n",
              rs[d], rc[d], a->name, a->meta_shape[d], d);
      return ERROR_CODE;
    }
    ks0[d] = rs[d] / a->shard[d];
    ks1[d] = ( rs[d] + rc[d] - 1 ) / a->shard[d];
    ks[d] = ks0[d];
    cbytes *= a->chunk[d];
  }
  for (;;) {
    if ( read_shard(z, a, ks, rs, rc, out, oprec, cbytes) != SUCCESS_CODE ) {
      ret = ERROR_CODE;
      break;
    }
    for (d=nd-1; d>=0; d--) {
      if ( ++ks[d] <= ks1[d] ) break;
      ks[d] = ks0[d];
    }
    if ( d < 0 ) break;
  }
  return ret;
}

/* ------------------------------------------------------------------ reading: the file layer */

static const jv_t *attrs_of( const zfile_t *z, const char *vname )
{
  int ia;
  if ( strcmp(vname, "global") == 0 ) return jv_get(z->gmeta, "attributes");
  ia = find_array(z, vname);
  return ia < 0 ? NULL : jv_get(z->arrays[ia]->meta, "attributes");
}

/* the File_* type of an attribute value (JSON numbers: integers or REAL8) and its length */
static int attr_type( const jv_t *v, int *len )
{
  const jv_t *e = v;
  int i;
  *len = 1;
  if ( v->t == 's' ) {
    *len = strlen(v->s);
    return File_TEXT;
  }
  if ( v->t == 'a' ) {
    *len = v->n;
    for (i=0; i<v->n; i++) if ( v->v[i]->t != 'n' ) return -1;
    for (i=0; i<v->n; i++) if ( strpbrk(v->v[i]->s, ".eE") ) return File_REAL8;
    return File_INTEGER4;
  }
  if ( e->t == 'n' ) return strpbrk(e->s, ".eE") ? File_REAL8 : File_INTEGER4;
  if ( e->t == 'b' ) return File_TEXT;
  return -1;
}

int zarr_get_dim_length( zfile_t *z, const char *dimname, int *len )
{
  int d = find_dim(z, dimname);
  if ( d < 0 ) return ERROR_CODE;
  *len = (int) z->dims[d].len;
  return SUCCESS_CODE;
}

int zarr_get_nvars( zfile_t *z, int *nvars )
{
  *nvars = z->narrays;
  return SUCCESS_CODE;
}

int zarr_get_varname( zfile_t *z, const int vid, char *name, const int len )
{
  if ( vid < 1 || vid > z->narrays || (int)strlen(z->arrays[vid-1]->name) > len-1 ) return ERROR_CODE;
  strcpy(name, z->arrays[vid-1]->name);
  return SUCCESS_CODE;
}

static void copy_text( char *dst, const char *src, const int size )
{
  int i = 0;
  if ( src ) for (; i<size-1 && src[i]; i++) dst[i] = src[i];
  dst[i] = '\0';
}

int zarr_get_datainfo( zfile_t *z, datainfo_t *dinfo, const char *varname, const int step,
                       const int suppress, const int fid )
{
  const zarray_t *a;
  const jv_t *at;
  int ia, i;
  ia = find_array(z, varname);
  if ( ia < 0 ) {
    if ( ! suppress ) fprintf(stderr, "Error: zarr: no array %s in %s\n", varname, z->path);
    return ERROR_CODE;
  }
  a = z->arrays[ia];
  if ( step > 1 ) {
    fprintf(stderr, "Error: zarr: %s has no time dimension (step %d)\n", varname, step);
    return ERROR_CODE;
  }
  dinfo->fid = fid;
  memset(dinfo->varname, 0, File_HSHORT);  /* a name of File_HSHORT characters has no terminator here */
  memcpy(dinfo->varname, varname, strlen(varname) < File_HSHORT ? strlen(varname) : File_HSHORT);
  at = jv_get(a->meta, "attributes");
  copy_text(dinfo->description, jv_str(jv_get(at, "long_name")) ? jv_str(jv_get(at, "long_name"))
                                                                 : jv_str(jv_get(at, "description")), File_HMID);
  copy_text(dinfo->units, jv_str(jv_get(at, "units")), File_HSHORT);
  copy_text(dinfo->standard_name, jv_str(jv_get(at, "standard_name")), File_HMID);
  dinfo->datatype = a->dtype;
  dinfo->rank = a->ndims;
  for (i=0; i<a->ndims; i++) {  /* Fortran order */
    strncpy(dinfo->dim_name+i*File_HSHORT, z->dims[a->dim[a->ndims-i-1]].name, File_HSHORT);
    dinfo->dim_size[i] = (int32_t) a->meta_shape[a->ndims-i-1];
  }
  dinfo->step = step;
  dinfo->time_start = 0.0;
  dinfo->time_end = 0.0;
  dinfo->time_units[0] = '\0';
  dinfo->calendar[0] = '\0';
  dinfo->natts = 0;
  for (i=0; at && at->t == 'o' && i<at->n && dinfo->natts < ATT_MAX; i++) {
    int type, len;
    if ( strcmp(at->keys[i], "long_name") == 0 || strcmp(at->keys[i], "description") == 0
         || strcmp(at->keys[i], "units") == 0 || strcmp(at->keys[i], "standard_name") == 0
         || strlen(at->keys[i]) > File_HSHORT-1 ) continue;
    type = attr_type(at->v[i], &len);
    if ( type < 0 ) continue;
    strcpy(dinfo->att_name+File_HSHORT*dinfo->natts, at->keys[i]);
    dinfo->att_type[dinfo->natts] = type;
    dinfo->att_len[dinfo->natts] = len;
    dinfo->natts++;
  }
  return SUCCESS_CODE;
}

int zarr_get_step_size( zfile_t *z, const char *varname, int *len )
{
  if ( find_array(z, varname) < 0 ) return ERROR_CODE;
  *len = 0;
  return SUCCESS_CODE;
}

/* an attribute as text (File_TEXT), or as numbers converted to type (File_INTEGER4, REAL4, REAL8)
   with at most len values */
int zarr_get_attribute( zfile_t *z, const char *vname, const char *key, const int type, void *value,
                        const int len, const int suppress )
{
  const jv_t *v = jv_get(attrs_of(z, vname), key);
  int i, n;
  if ( v == NULL ) {
    if ( ! suppress ) fprintf(stderr, "Error: zarr: no attribute %s of %s in %s\n", key, vname, z->path);
    return ERROR_CODE;
  }
  if ( type == File_TEXT ) {
    const char *s = v->t == 's' ? v->s : v->t == 'b' ? ( v->b ? "true" : "false" ) : NULL;
    if ( s == NULL || (int)strlen(s) > len-1 ) return ERROR_CODE;
    strcpy((char*)value, s);
    return SUCCESS_CODE;
  }
  n = v->t == 'a' ? v->n : 1;
  if ( n > len ) return ERROR_CODE;
  for (i=0; i<n; i++) {
    const jv_t *e = v->t == 'a' ? v->v[i] : v;
    double d;
    if ( e->t == 'n' ) d = strtod(e->s, NULL);
    else if ( e->t == 's' && strcmp(e->s, "NaN") == 0 ) d = NAN;
    else return ERROR_CODE;
    switch ( type ) {
    case File_INTEGER4: ((int*)value)[i]    = (int) d;   break;
    case File_REAL4:    ((float*)value)[i]  = (float) d; break;
    case File_REAL8:    ((double*)value)[i] = d;         break;
    default: return ERROR_CODE;
    }
  }
  return SUCCESS_CODE;
}

/* a region (Fortran order, 1-based; start NULL or start[0] <= 0: the whole array) as precision
   (4 or 8); missing values become RMISS and scale_factor and add_offset are applied, as for NetCDF */
int zarr_read_data( zfile_t *z, void *var, const datainfo_t *dinfo, const int precision,
                    const int *start, const int *count )
{
  const zarray_t *a;
  size_t rs[RANK_MAX], rc[RANK_MAX], n = 1, i;
  double misval, factor, offset;
  int ia, d, has_mis, has_f, has_o;
  ia = find_array_dinfo(z, dinfo->varname);
  if ( ia < 0 || ( precision != 4 && precision != 8 ) ) return ERROR_CODE;
  a = z->arrays[ia];
  for (d=0; d<a->ndims; d++) {
    if ( start == NULL || start[0] <= 0 || count == NULL || count[0] <= 0 ) {
      rs[d] = 0;
      rc[d] = a->meta_shape[d];
    } else {
      rs[a->ndims-d-1] = start[d] - 1;
      rc[a->ndims-d-1] = count[d];
    }
  }
  for (d=0; d<a->ndims; d++) n *= rc[d];
  if ( read_region(z, a, rs, rc, var, precision) != SUCCESS_CODE ) return ERROR_CODE;
  has_mis = zarr_get_attribute(z, a->name, "missing_value", File_REAL8, &misval, 1, 1) == SUCCESS_CODE;
  has_f = zarr_get_attribute(z, a->name, "scale_factor", File_REAL8, &factor, 1, 1) == SUCCESS_CODE;
  has_o = zarr_get_attribute(z, a->name, "add_offset", File_REAL8, &offset, 1, 1) == SUCCESS_CODE;
  if ( ! has_f ) factor = 1.0;
  if ( ! has_o ) offset = 0.0;
  if ( precision == 8 ) {
    double *v = (double*) var;
    if ( has_mis && (float)misval != (float)RMISS )
      for (i=0; i<n; i++) if ( v[i] == misval ) v[i] = RMISS;
    if ( has_f || has_o ) for (i=0; i<n; i++) v[i] = v[i] * factor + offset;
  } else {
    float *v = (float*) var;
    if ( has_mis && (float)misval != (float)RMISS )
      for (i=0; i<n; i++) if ( v[i] == (float)misval ) v[i] = RMISS;
    if ( has_f || has_o ) for (i=0; i<n; i++) v[i] = v[i] * (float)factor + (float)offset;
  }
  return SUCCESS_CODE;
}

/* a region (Fortran order, 1-based) of the array name in its stored type (oprec 0) or as float or
   double (oprec 4, 8), without the conversions of zarr_read_data */
int zarr_read_typed( zfile_t *z, const char *name, void *data, const int oprec, const int ndims,
                     const int *start, const int *count )
{
  const zarray_t *a;
  size_t rs[RANK_MAX], rc[RANK_MAX];
  int ia, d;
  ia = find_array(z, name);
  if ( ia < 0 ) {
    fprintf(stderr, "Error: zarr: no array %s in %s\n", name, z->path);
    return ERROR_CODE;
  }
  a = z->arrays[ia];
  if ( ndims != a->ndims ) {
    fprintf(stderr, "Error: zarr: %s has %d dimensions, read with %d\n", name, a->ndims, ndims);
    return ERROR_CODE;
  }
  for (d=0; d<ndims; d++) {
    rs[ndims-d-1] = start[d] - 1;
    rc[ndims-d-1] = count[d];
  }
  return read_region(z, a, rs, rc, data, oprec);
}

/* the File_* type, the number of dimensions and the shape (Fortran order) of an array */
int zarr_inq_var( zfile_t *z, const char *name, int *dtype, int *ndims, int *shape )
{
  const zarray_t *a;
  int ia, d;
  ia = find_array(z, name);
  if ( ia < 0 ) return ERROR_CODE;
  a = z->arrays[ia];
  *dtype = a->dtype;
  *ndims = a->ndims;
  for (d=0; d<a->ndims; d++) shape[d] = (int) a->meta_shape[a->ndims-d-1];
  return SUCCESS_CODE;
}
