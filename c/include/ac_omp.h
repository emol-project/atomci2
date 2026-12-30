/*
 * ac_omp.h -- <omp.h> when the compiler has OpenMP, and otherwise one-thread
 * stand-ins for the three OpenMP calls the C tools make. With them the tools
 * build without OpenMP (OMPFLAGS=, or a compiler with no -fopenmp, such as
 * Apple's clang): every "#pragma omp" is then ignored and the code runs on one
 * thread with the same results.
 */
#ifndef AC_OMP_H
#define AC_OMP_H

#ifdef _OPENMP
#include <omp.h>
#else
#include <time.h>

static inline int omp_get_thread_num(void) { return 0; }
static inline int omp_get_max_threads(void) { return 1; }
static inline double omp_get_wtime(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#endif

#endif
