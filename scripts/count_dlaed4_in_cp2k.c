/* LD_PRELOAD: every process appends to $DLAED4_LOG at its end: number of DLAED4 calls and how many returned info /= 0 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
typedef void (*dlaed4_t)(int*,int*,double*,double*,double*,double*,double*,int*);
static long failures=0, calls=0; static dlaed4_t real;
__attribute__((constructor)) static void find(void){ real=(dlaed4_t)dlsym(RTLD_NEXT,"dlaed4_"); }
void dlaed4_(int*n,int*i,double*d,double*z,double*delta,double*rho,double*dlam,int*info){
  if(!real) find(); real(n,i,d,z,delta,rho,dlam,info); __sync_fetch_and_add(&calls,1); if(*info) __sync_fetch_and_add(&failures,1);
}
__attribute__((destructor)) static void report(void){ const char*f=getenv("DLAED4_LOG"); if(f&&calls){FILE*o=fopen(f,"a"); if(o){fprintf(o,"calls %ld failed %ld\n",calls,failures); fclose(o);}} }
