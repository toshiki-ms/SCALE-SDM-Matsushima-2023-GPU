
#include "./dSFMT-src-2.2.3/dSFMT.h"

void
dsfmt_get_min_array_size_(int* size)
{
  *size = dsfmt_get_min_array_size();
}

void
size_of_dsfmt_t_(int* size)
{
  *size = sizeof(dsfmt_t);
}

void
dsfmt_init_gen_rand_(void* dsfmt, int* seed)
{
  dsfmt_init_gen_rand((dsfmt_t*)dsfmt, (uint32_t)*seed);
}

void
dsfmt_fill_array_close_open_(void* dsfmt, double* value, int* size)
{
  dsfmt_fill_array_close_open((dsfmt_t*)dsfmt, value, *size);
}
