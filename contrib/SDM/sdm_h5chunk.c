/*
 * Parallel compression of the SD restart variables (sdm_restart_create and sdm_restart_read in
 * sdm_file.F90).
 *
 * Write: the file is defined through NetCDF as before (1-D chunked variables with the filters
 * shuffle and deflate) and closed; then the data of each variable are written here: several threads
 * apply the two filters to the chunks (the shuffle of HDF5, then a zlib stream from libdeflate,
 * which the deflate filter of HDF5 reads), and the compressed chunks are written in order with HDF5
 * direct chunk writes. The file has the same variables, filters and chunks as when NetCDF writes
 * the data; only the compressed bytes differ.
 *
 * Read: the compressed chunks are read in order with HDF5 direct chunk reads and several threads
 * undo the filters (inflate, then the shuffle) into the array; the values are those NetCDF reads.
 */
#define _GNU_SOURCE
#include <hdf5.h>
#include <libdeflate.h>
#include <pthread.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_THREADS 64

typedef struct {
  const unsigned char *data;  /* n elements of elem bytes */
  const signed char *valid;   /* NULL, or 0 where the element is replaced by undef */
  const unsigned char *undef; /* elem bytes */
  int64_t n, chunk, nchunks;
  int elem, level;
  unsigned char **out;        /* compressed chunks */
  size_t *outsize;
  int64_t next;               /* next chunk to take */
  int failed;
  pthread_mutex_t mutex;
} job_t;

static void *compress_chunks( void *arg )
{
  job_t *j = (job_t*) arg;
  const size_t bytes = (size_t)j->chunk * (size_t)j->elem;
  struct libdeflate_compressor *c = libdeflate_alloc_compressor(j->level);
  unsigned char *shuffled = (unsigned char*) malloc(bytes);
  if ( c == NULL || shuffled == NULL ) {
    pthread_mutex_lock(&j->mutex);
    j->failed = 1;
    pthread_mutex_unlock(&j->mutex);
  }
  for (;;) {
    int64_t k, first, count, i;
    int b;
    size_t bound;
    pthread_mutex_lock(&j->mutex);
    k = j->failed ? j->nchunks : j->next++;
    pthread_mutex_unlock(&j->mutex);
    if ( k >= j->nchunks ) break;

    /* shuffle filter of HDF5 on the whole chunk: byte b of element i goes to b*chunk + i; the part
       of an edge chunk beyond the variable is not read back and is set to zero */
    first = k * j->chunk;
    count = j->n - first < j->chunk ? j->n - first : j->chunk;
    if ( count < j->chunk ) memset(shuffled, 0, bytes);
    for (b = 0; b < j->elem; b++) {
      const unsigned char *src = j->data + (size_t)first * j->elem + b;
      unsigned char *dst = shuffled + (size_t)b * j->chunk;
      if ( j->valid ) {
        const signed char *v = j->valid + first;
        const unsigned char u = j->undef[b];
        for (i = 0; i < count; i++) dst[i] = v[i] ? src[(size_t)i * j->elem] : u;
      } else {
        for (i = 0; i < count; i++) dst[i] = src[(size_t)i * j->elem];
      }
    }

    bound = libdeflate_zlib_compress_bound(c, bytes);
    j->out[k] = (unsigned char*) malloc(bound);
    j->outsize[k] = j->out[k] ? libdeflate_zlib_compress(c, shuffled, bytes, j->out[k], bound) : 0;
    if ( j->outsize[k] == 0 ) {
      pthread_mutex_lock(&j->mutex);
      j->failed = 1;
      pthread_mutex_unlock(&j->mutex);
    }
  }
  free(shuffled);
  if ( c ) libdeflate_free_compressor(c);
  return NULL;
}

static int thread_count( int64_t nchunks )
{
  const char *env = getenv("SDM_IO_THREADS");
  cpu_set_t set;
  int n = 1;
  if ( env != NULL ) n = atoi(env);
  else if ( sched_getaffinity(0, sizeof(set), &set) == 0 ) n = CPU_COUNT(&set);
  if ( n > MAX_THREADS ) n = MAX_THREADS;
  if ( n > nchunks ) n = (int) nchunks;
  return n < 1 ? 1 : n;
}

/* Open a closed NetCDF-4 file for the chunk writes (write = 1) or reads; < 0 on error. */
int64_t sdm_h5_open( const char *fname, int write )
{
  return (int64_t) H5Fopen(fname, write ? H5F_ACC_RDWR : H5F_ACC_RDONLY, H5P_DEFAULT);
}

int sdm_h5_close( int64_t fid )
{
  return H5Fclose((hid_t) fid) < 0 ? -1 : 0;
}

/* Write variable name (n elements of elem bytes) with deflate level `level`; where valid (if not
   NULL) is 0 the element is written as undef (elem bytes). 0 on success. */
int sdm_h5_write_var( int64_t fid, const char *name, const void *data, int64_t n, int elem, int level,
                      const signed char *valid, const void *undef )
{
  hid_t dset, dcpl, type;
  hsize_t chunk;
  unsigned int flags, cd[8];
  size_t ncd;
  int nthreads, t, ret = 0;
  int64_t k;
  job_t j;
  pthread_t th[MAX_THREADS];

  dset = H5Dopen2((hid_t) fid, name, H5P_DEFAULT);
  if ( dset < 0 ) { fprintf(stderr, "sdm_h5_write_var: no variable %s\n", name); return -1; }

  /* the variable must be as sdm_file.F90 defines it: 1-D chunks, shuffle then deflate */
  dcpl = H5Dget_create_plist(dset);
  type = H5Dget_type(dset);
  ncd = 8;
  if ( H5Pget_layout(dcpl) != H5D_CHUNKED || H5Pget_chunk(dcpl, 1, &chunk) != 1 ||
       H5Pget_nfilters(dcpl) != 2 ||
       H5Pget_filter2(dcpl, 0, &flags, &ncd, cd, 0, NULL, NULL) != H5Z_FILTER_SHUFFLE ||
       ( ncd = 8, H5Pget_filter2(dcpl, 1, &flags, &ncd, cd, 0, NULL, NULL) ) != H5Z_FILTER_DEFLATE ||
       H5Tget_size(type) != (size_t) elem ) {
    fprintf(stderr, "sdm_h5_write_var: %s is not a 1-D chunked variable with shuffle and deflate "
            "of %d-byte elements\n", name, elem);
    H5Tclose(type); H5Pclose(dcpl); H5Dclose(dset);
    return -1;
  }
  H5Tclose(type);
  H5Pclose(dcpl);

  j.data = (const unsigned char*) data;
  j.valid = valid;
  j.undef = (const unsigned char*) undef;
  j.n = n;
  j.chunk = (int64_t) chunk;
  j.nchunks = n > 0 ? ( n + j.chunk - 1 ) / j.chunk : 0;
  j.elem = elem;
  j.level = level;
  j.next = 0;
  j.failed = 0;
  j.out = (unsigned char**) calloc(j.nchunks > 0 ? j.nchunks : 1, sizeof(unsigned char*));
  j.outsize = (size_t*) calloc(j.nchunks > 0 ? j.nchunks : 1, sizeof(size_t));
  pthread_mutex_init(&j.mutex, NULL);

  nthreads = thread_count(j.nchunks);
  for (t = 1; t < nthreads; t++) pthread_create(&th[t], NULL, compress_chunks, &j);
  compress_chunks(&j);
  for (t = 1; t < nthreads; t++) pthread_join(th[t], NULL);

  if ( j.failed ) {
    fprintf(stderr, "sdm_h5_write_var: compression of %s failed\n", name);
    ret = -1;
  }
  for (k = 0; k < j.nchunks && ret == 0; k++) {
    hsize_t offset = (hsize_t) k * chunk;
    if ( H5Dwrite_chunk(dset, H5P_DEFAULT, 0, &offset, j.outsize[k], j.out[k]) < 0 ) {
      fprintf(stderr, "sdm_h5_write_var: writing chunk %lld of %s failed\n", (long long) k, name);
      ret = -1;
    }
  }
  for (k = 0; k < j.nchunks; k++) free(j.out[k]);
  free(j.out);
  free(j.outsize);
  pthread_mutex_destroy(&j.mutex);
  if ( H5Dclose(dset) < 0 ) ret = -1;
  return ret;
}

/* ------------------------------------------------------------------------------------------- */

typedef struct {
  unsigned char *data;        /* n elements of elem bytes (output) */
  int64_t n, chunk, nchunks;
  int elem, shuffle, deflate; /* filters of the variable, in this order */
  unsigned char **in;         /* stored chunks (NULL: not allocated, fill) */
  size_t *insize;
  unsigned *mask;             /* filter mask of every stored chunk */
  const unsigned char *fill;  /* fill value (elem bytes) */
  int64_t next;
  int failed;
  pthread_mutex_t mutex;
} rjob_t;

static void *expand_chunks( void *arg )
{
  rjob_t *j = (rjob_t*) arg;
  const size_t bytes = (size_t)j->chunk * (size_t)j->elem;
  struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
  unsigned char *buf = (unsigned char*) malloc(bytes);
  if ( d == NULL || buf == NULL ) {
    pthread_mutex_lock(&j->mutex);
    j->failed = 1;
    pthread_mutex_unlock(&j->mutex);
  }
  for (;;) {
    int64_t k, first, count, i;
    int b;
    const unsigned char *raw;
    unsigned char *dst;
    pthread_mutex_lock(&j->mutex);
    k = j->failed ? j->nchunks : j->next++;
    pthread_mutex_unlock(&j->mutex);
    if ( k >= j->nchunks ) break;

    first = k * j->chunk;
    count = j->n - first < j->chunk ? j->n - first : j->chunk;
    dst = j->data + (size_t)first * j->elem;
    if ( j->in[k] == NULL ) {  /* never written: the fill value, as HDF5 gives */
      for (i = 0; i < count; i++) memcpy(dst + (size_t)i * j->elem, j->fill, j->elem);
      continue;
    }
    raw = j->in[k];
    if ( j->deflate && ! ( j->mask[k] & ( 1u << ( j->shuffle ? 1 : 0 ) ) ) ) {
      size_t got = 0;
      if ( libdeflate_zlib_decompress(d, j->in[k], j->insize[k], buf, bytes, &got) != LIBDEFLATE_SUCCESS ||
           got != bytes ) {
        pthread_mutex_lock(&j->mutex);
        j->failed = 1;
        pthread_mutex_unlock(&j->mutex);
        continue;
      }
      raw = buf;
    } else if ( j->insize[k] != bytes ) {
      pthread_mutex_lock(&j->mutex);
      j->failed = 1;
      pthread_mutex_unlock(&j->mutex);
      continue;
    }
    if ( j->shuffle && ! ( j->mask[k] & 1u ) && j->elem > 1 ) {  /* undo the shuffle of HDF5 */
      for (b = 0; b < j->elem; b++) {
        const unsigned char *src = raw + (size_t)b * j->chunk;
        unsigned char *out = dst + b;
        for (i = 0; i < count; i++) out[(size_t)i * j->elem] = src[i];
      }
    } else {
      memcpy(dst, raw, (size_t)count * j->elem);
    }
  }
  free(buf);
  if ( d ) libdeflate_free_decompressor(d);
  return NULL;
}

/* Read the first n elements (elem bytes each) of variable name; 0 on success. The variable must
   be 1-D and chunked, with the filters shuffle and/or deflate only, and elements of elem bytes. */
int sdm_h5_read_var( int64_t fid, const char *name, void *data, int64_t n, int elem )
{
  hid_t dset, dcpl, type, space;
  hsize_t chunk, len;
  unsigned int flags, cd[8];
  size_t ncd;
  int nf, f, nthreads, t, ret = 0, shuffle = 0, deflate = 0;
  int64_t k;
  unsigned char fill[16];
  rjob_t j;
  pthread_t th[MAX_THREADS];

  dset = H5Dopen2((hid_t) fid, name, H5P_DEFAULT);
  if ( dset < 0 ) { fprintf(stderr, "sdm_h5_read_var: no variable %s\n", name); return -1; }
  dcpl = H5Dget_create_plist(dset);
  type = H5Dget_type(dset);
  space = H5Dget_space(dset);
  nf = H5Pget_nfilters(dcpl);
  for (f = 0; f < nf; f++) {
    H5Z_filter_t id;
    ncd = 8;
    id = H5Pget_filter2(dcpl, (unsigned) f, &flags, &ncd, cd, 0, NULL, NULL);
    if ( id == H5Z_FILTER_SHUFFLE && f == 0 ) shuffle = 1;
    else if ( id == H5Z_FILTER_DEFLATE && f == nf - 1 ) deflate = 1;
    else nf = -1;
  }
  if ( H5Pget_layout(dcpl) != H5D_CHUNKED || H5Pget_chunk(dcpl, 1, &chunk) != 1 || nf < 0 ||
       H5Tget_size(type) != (size_t) elem || elem > 16 ||
       H5Sget_simple_extent_ndims(space) != 1 || H5Sget_simple_extent_dims(space, &len, NULL) != 1 ||
       (int64_t) len < n ) {
    fprintf(stderr, "sdm_h5_read_var: %s is not a 1-D chunked variable of at least %lld %d-byte "
            "elements with the filters shuffle and deflate only\n", name, (long long) n, elem);
    H5Sclose(space); H5Tclose(type); H5Pclose(dcpl); H5Dclose(dset);
    return -1;
  }
  memset(fill, 0, sizeof(fill));
  H5Pget_fill_value(dcpl, type, fill);
  H5Sclose(space);

  j.data = (unsigned char*) data;
  j.n = n;
  j.chunk = (int64_t) chunk;
  j.nchunks = n > 0 ? ( n + j.chunk - 1 ) / j.chunk : 0;
  j.elem = elem;
  j.shuffle = shuffle;
  j.deflate = deflate;
  j.fill = fill;
  j.next = 0;
  j.failed = 0;
  j.in = (unsigned char**) calloc(j.nchunks > 0 ? j.nchunks : 1, sizeof(unsigned char*));
  j.insize = (size_t*) calloc(j.nchunks > 0 ? j.nchunks : 1, sizeof(size_t));
  j.mask = (unsigned*) calloc(j.nchunks > 0 ? j.nchunks : 1, sizeof(unsigned));
  pthread_mutex_init(&j.mutex, NULL);

  /* the stored chunks, in order (HDF5 is used by this thread only) */
  for (k = 0; k < j.nchunks && ret == 0; k++) {
    hsize_t offset = (hsize_t) k * chunk, size = 0;
    uint32_t mask = 0;
    if ( H5Dget_chunk_storage_size(dset, &offset, &size) < 0 ) size = 0;
    if ( size == 0 ) continue;
    j.in[k] = (unsigned char*) malloc((size_t) size);
    j.insize[k] = (size_t) size;
    if ( j.in[k] == NULL || H5Dread_chunk(dset, H5P_DEFAULT, &offset, &mask, j.in[k]) < 0 ) {
      fprintf(stderr, "sdm_h5_read_var: reading chunk %lld of %s failed\n", (long long) k, name);
      ret = -1;
    }
    j.mask[k] = mask;
  }

  if ( ret == 0 ) {
    nthreads = thread_count(j.nchunks);
    for (t = 1; t < nthreads; t++) pthread_create(&th[t], NULL, expand_chunks, &j);
    expand_chunks(&j);
    for (t = 1; t < nthreads; t++) pthread_join(th[t], NULL);
    if ( j.failed ) {
      fprintf(stderr, "sdm_h5_read_var: decompression of %s failed\n", name);
      ret = -1;
    }
  }
  for (k = 0; k < j.nchunks; k++) free(j.in[k]);
  free(j.in);
  free(j.insize);
  free(j.mask);
  pthread_mutex_destroy(&j.mutex);
  H5Tclose(type);
  H5Pclose(dcpl);
  if ( H5Dclose(dset) < 0 ) ret = -1;
  return ret;
}
