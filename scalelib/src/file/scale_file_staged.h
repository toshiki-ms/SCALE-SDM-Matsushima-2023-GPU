#ifndef SCALE_FILE_STAGED_H
#define SCALE_FILE_STAGED_H

/*
 * Data of a write that become valid later, as the history data that a GPU kernel writes into
 * pinned host memory (scale_file_history_cuda.cu). The writer calls ready (0: the data are valid)
 * before it reads data, and release when it no longer needs them. With the output worker
 * (option "async") both are called by the worker, so that the model does not wait for the data.
 */
typedef struct file_staged {
  void *data;
  int (*ready)( struct file_staged *s );
  void (*release)( struct file_staged *s );
} file_staged_t;

/* status of a write of the output worker whose staged data could not be made valid (reported by ready) */
#define FILE_STAGED_ERROR (-1001)

#endif
