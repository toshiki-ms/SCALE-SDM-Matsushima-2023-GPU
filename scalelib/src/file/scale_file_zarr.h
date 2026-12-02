#ifndef __SCALE_FILE_ZARR_H__
#define __SCALE_FILE_ZARR_H__
/*
 * Zarr v3 stores for the SCALE file layer (scale_file_zarr.c), called by scale_file_netcdf.c for a
 * file created by file_create_zarr_c. The arguments follow the file_*_c functions in scale_file.h.
 */
#include "scale_file.h"

typedef struct zfile zfile_t;

/* status of a queued chunk write that failed (it prints its own message) */
#define ZARR_JOB_ERROR (-1000)

/* queue a job for the output worker of scale_file_netcdf.c; the job frees its argument */
extern int file_aio_job_c( int (*job)( void* ), void *arg, size_t bytes );

extern int zarr_create( zfile_t **z, const char *fname, MPI_Comm comm );
extern int zarr_set_option( zfile_t *z, const char *key, const char *val );
extern int zarr_set_tunits( zfile_t *z, const char *time_units, const char *calendar );
/* type: File_TEXT, File_INTEGER4, File_REAL4 or File_REAL8 */
extern int zarr_set_attribute( zfile_t *z, const char *vname, const char *key,
                               const int type, const void *value, const int len );
extern int zarr_add_associatedvariable( zfile_t *z, const char *vname );
extern int zarr_put_axis( zfile_t *z, const char *name, const char *desc, const char *units,
                          const char *dim_name, const int dtype, const void *val, const int size,
                          const int precision );
extern int zarr_def_axis( zfile_t *z, const char *name, const char *desc, const char *units,
                          const char *dim_name, const int dtype, const int dim_size, const int bounds );
extern int zarr_write_axis( zfile_t *z, const char *name, const void *val, const int precision,
                            const int *start, const int *count );
extern int zarr_put_associatedcoordinate( zfile_t *z, const char *name, const char *desc,
                                          const char *units, const char **dim_names, const int ndims,
                                          const int dtype, const void *val, const int precision );
extern int zarr_def_associatedcoordinate( zfile_t *z, const char *name, const char *desc,
                                          const char *units, const char **dim_names, const int ndims,
                                          const int dtype );
extern int zarr_write_associatedcoordinate( zfile_t *z, const char *name, const void *val,
                                            const int ndims, const int precision,
                                            const int *start, const int *count );
extern int zarr_add_variable( zfile_t *z, int *vid, const char *varname, const char *desc,
                              const char *units, const char *stdname, const char **dims,
                              const int ndims, const int dtype, const double tint, const bool tavg );
extern int zarr_write_data( zfile_t *z, const int vid, const void *var, const double t_start,
                            const double t_end, const int ndims, const int precision,
                            const int *start, const int *count );
extern int zarr_write_staged( zfile_t *z, const int vid, file_staged_t *staged, const double t_start,
                              const double t_end, const int ndims, const int precision,
                              const int *start, const int *count );
/* direct use (SD history): growing dimensions, arrays of any type, whole chunks only */
extern int zarr_def_dim( zfile_t *z, const char *name, const int len );
extern int zarr_def_var( zfile_t *z, int *vid, const char *name, const int dtype, const char **dims,
                         const int ndims, const double tint, const double fill, const int fill_attr );
extern int zarr_write_typed( zfile_t *z, const int vid, const void *data, const int sprec,
                             const double t_start, const double t_end, const int ndims,
                             const int *start, const int *count, const int pad );
extern int zarr_flush( zfile_t *z );
extern int zarr_close( zfile_t *z, const int abort );
/* reading (each process on its own) */
extern int zarr_open( zfile_t **z, const char *fname );
extern int zarr_get_dim_length( zfile_t *z, const char *dimname, int *len );
extern int zarr_get_nvars( zfile_t *z, int *nvars );
extern int zarr_get_varname( zfile_t *z, const int vid, char *name, const int len );
extern int zarr_get_datainfo( zfile_t *z, datainfo_t *dinfo, const char *varname, const int step,
                              const int suppress, const int fid );
extern int zarr_get_step_size( zfile_t *z, const char *varname, int *len );
extern int zarr_get_attribute( zfile_t *z, const char *vname, const char *key, const int type,
                               void *value, const int len, const int suppress );
extern int zarr_read_data( zfile_t *z, void *var, const datainfo_t *dinfo, const int precision,
                           const int *start, const int *count );
extern int zarr_read_typed( zfile_t *z, const char *name, void *data, const int oprec, const int ndims,
                            const int *start, const int *count );
extern int zarr_inq_var( zfile_t *z, const char *name, int *dtype, int *ndims, int *shape );

#endif
