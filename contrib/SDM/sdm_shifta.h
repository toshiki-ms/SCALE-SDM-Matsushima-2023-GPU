! nvfortran has no SHIFTA intrinsic (Fortran 2008 arithmetic right shift).
! A macro keeps the expression inline so the loops still vectorize.
#ifdef NVIDIA
#define shifta(i,s) merge(ishft((i),-(s)),not(ishft(not(i),-(s))),(i)>=0)
#endif
