/* counts the calls of LAPACK DLAED4 that return info /= 0; linked before OpenBLAS and ScaLAPACK */
#define _GNU_SOURCE
#include <dlfcn.h>
typedef void (*dlaed4_t)(int*,int*,double*,double*,double*,double*,double*,int*);
static int failures=0, calls=0;
void dlaed4_(int*n,int*i,double*d,double*z,double*delta,double*rho,double*dlam,int*info){
  static dlaed4_t real; if(!real) real=(dlaed4_t)dlsym(RTLD_NEXT,"dlaed4_");
  real(n,i,d,z,delta,rho,dlam,info); __sync_fetch_and_add(&calls,1); if(*info) __sync_fetch_and_add(&failures,1);
}
void dlaed4_counts_(int*c,int*f){*c=calls;*f=failures;calls=0;failures=0;}
