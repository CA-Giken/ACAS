#ifndef NAPPROXH
#define NAPPROXH

#include "lu.h"

template <typename buffer_t> inline int approx(int dim,buffer_t *dat,int samp,float *ans){
  float snv[POLYNOMINAL];
  float snn[POLYNOMINAL*2];
  for(int i=0;i<dim;i++) snn[2*i]=snn[2*i+1]=snv[i]=0;
  int hamp=samp/2;
  for(int i=0,n=-hamp;i<samp;i++,n++){
    float nn=1;
    float y=dat[i];
    float gmma=(float)n/hamp;
    for(int d=0;d<dim*2;d++,nn*=gmma){
      snn[d]+=nn;
      if(d<dim) snv[d]+=nn*y;
    }
  }
  float lu[POLYNOMINAL*POLYNOMINAL];
  float *tg=lu;
  for(int i=0;i<dim;i++){
    float *sc=snn+i;
    for(int j=0;j<dim;j++,tg++) *tg=sc[j];
  }
  int pivot[POLYNOMINAL];
  LU_decomposition(dim, pivot, lu);
  LU_solver(dim, pivot, lu, snv, ans);
  return hamp;
}

#endif
