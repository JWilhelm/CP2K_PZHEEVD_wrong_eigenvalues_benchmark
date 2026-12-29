/* Linked with --wrap: call number FAIL_CALL of DLAED4/SLAED4 on MPI process FAIL_RANK returns a wrong root and INFO = 1. Counts all failed calls. */
#include <stdlib.h>
#include <mpi.h>
static long calls = 0; static int fails = 0;
static int selected(void) {
  const char *c = getenv("FAIL_CALL"), *r = getenv("FAIL_RANK"); int me;
  calls++; if (!c || !r) return 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &me); return calls == atol(c) && me == atoi(r);
}
#define WRAP(name, T) \
void __real_##name(int*, int*, T*, T*, T*, T*, T*, int*); \
void __wrap_##name(int *n, int *i, T *d, T *z, T *delta, T *rho, T *dlam, int *info) { \
  __real_##name(n, i, d, z, delta, rho, dlam, info); \
  if (selected()) { T s = (T)0.01; *dlam += s; for (int j = 0; j < *n; j++) delta[j] -= s; *info = 1; } \
  if (*info) fails++; }
WRAP(dlaed4_, double)
WRAP(slaed4_, float)
void laed4_reset_(void) { calls = 0; fails = 0; }
void laed4_fails_(int *f) { *f = fails; }
