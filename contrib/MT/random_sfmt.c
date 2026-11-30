
#include "./SFMT-src-1.5.1/SFMT.h"

void
sfmt_get_min_array_size32_(void* sfmt, int* size)
{
  *size = sfmt_get_min_array_size32((sfmt_t*)sfmt);
}

void
size_of_sfmt_t_(int* size)
{
  *size = sizeof(sfmt_t);
}

void
sfmt_init_gen_rand_(void* sfmt, int* seed)
{
  sfmt_init_gen_rand((sfmt_t*)sfmt, (uint32_t)*seed);
}

void
sfmt_fill_array_close_open_(void* sfmt, float* value, int* size)
{
  uint32_t value2[*size];
  int i;
  float factor = 1.0f / 16777216.0f;
    
  sfmt_fill_array32((sfmt_t*)sfmt, value2, *size);
  for (i = 0; i < *size; i++)
    value[i] = ( value2[i] >> 8 ) * factor ;
}

