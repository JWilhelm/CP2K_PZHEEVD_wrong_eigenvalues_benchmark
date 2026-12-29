/* LD_PRELOAD: call number INJECT_CALL of DLAED4 on rank 0 returns a root that is not converged, with info = 1, as in Reference-LAPACK issue 1166 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdlib.h>
typedef void (*dlaed4_t)(int*,int*,double*,double*,double*,double*,double*,int*); static long calls=0;
void dlaed4_(int*n,int*i,double*d,double*z,double*delta,double*rho,double*dlam,int*info){
  static dlaed4_t real; if(!real) real=(dlaed4_t)dlsym(RTLD_NEXT,"dlaed4_"); real(n,i,d,z,delta,rho,dlam,info);
  const char*r=getenv("OMPI_COMM_WORLD_RANK"),*c=getenv("INJECT_CALL"); long k=__sync_add_and_fetch(&calls,1);
  if(c&&k==atol(c)&&(!r||atoi(r)==0)){ double s=0.3*(*rho)*z[*i-1]*z[*i-1]+1e-3; *dlam+=s; for(int j=0;j<*n;j++) delta[j]-=s; *info=1; }
}
