#include "Dcore.h"
//#include  "QPL.h"

//Macros
#define MAX(a,b) ((a)>(b)? a:b)
#define MIN(a,b) ((a)<(b)? a:b)
#define SAT(val,min,max) if(val<min) val=min; else if(val>max) val=max;
#define SQR(a) ((a)*(a))
#define CUB(a) ((a)*(a)*(a))
#define DOMAIN(x,a,b) ((x)>=(a) && (x)<=(b))
#define LSBSEL(sig,x,y) (((sig)&1)? x:y)
#define SGNSEL(sig,x,y) ((sig)>0? x:y)
#define ARRSZ(var) (sizeof(var)/sizeof(var[0]))
#define ARRINIT(var,val) for(int i=0;i<ARRSZ(var);i++) var[i]=val

#ifndef UNITTEST
#include <SetTimeout.h>
#include <ServoCAST.h>
#endif

namespace algor{
//consts
const float m_2pi=M_PI*2;       //Q.28  6.28...
const float m_inv8pi=1/M_PI/8;  //Q.35  0.039...
//elapsed time
uint16_t revs;
uint16_t cstate;   //control state
uint16_t ucmd;
//observer vars
float wh;             //Q.18
float wrps;           //Q.18
float wro;            //Q.18
float wmax;           //Q.18
float bh;             //Q.13
float hcoef1;         //Q.23
float hcoef2;         //Q.17
float bfn;            //Q.24
float kcoef1;         //Q.23
float kcoef2;         //Q.17
float bfk;          //Q.23
float sbfk;          //Q.18
float duty;           //Q.31
//digital filter
float dfbfn[80];  //Q.24

//accel mode
uint16_t iwovrd;
uint32_t istamp;
float icorrz;      //sum
float icorrl;      //local minimum
int32_t icorrs;     //index
int32_t icorrd;    //denominator
//PI mode
float zinteg;    //0-300
float zintmax;  //0-300
int32_t zwtmr;
int32_t zwsum;
int32_t zzsum;
/**************************************************************************/
template <typename data_t> static data_t min(data_t x,data_t y){ return MIN(x,y);}
template <typename data_t> static data_t max(data_t x,data_t y){ return MAX(x,y);}
template <typename data_t> static data_t satuate(data_t val,int lo,int hi){
  data_t rv=val;
  if(rv<lo) rv=lo;
  else if(rv>hi) rv=hi;
  return rv;
}
template <typename data_t> static data_t interp(data_t y1,data_t y2,int dx,int w){
  if(w<0 || dx==0) return y1;
  else if(w>=dx) return y2;
  return (y2*w+y1*(dx-w))/dx;
}
int readTbl4k(int p,int w){
  int x1=PRM_ReadData(p)<<4;
  int x2=PRM_ReadData(p+2)<<4;
  if(w<0) w=0;
  if(w>4095) w=4095;
  if(w<x1) return PRM_ReadData(p+1);
  while(x2<w){
    x1=x2;
    p+=2;
    x2=PRM_ReadData(p+2)<<4;
    if(x2<x1) return PRM_ReadData(p+1);
  }
  int y1=PRM_ReadData(p+1);
  int y2=PRM_ReadData(p+3);
  return interp<int>(y1,y2,x2-x1,w-x1);
}
int readProf(int prof_tbl,int prof_tmsec){
  auto hval=readTbl4k(prof_tbl,prof_tmsec);
  return hval;
}
int readPoint(int prof,int p1,int &x1){
  int adds=prof+(p1<<1);
  x1=PRM_ReadData(adds)<<4;
  return PRM_ReadData(adds+1);
}
int nextProf(int prof){
  for(;;prof+=2){
    int t0,y0=readPoint(prof,0,t0);
    int t1,y1=readPoint(prof,1,t1);
    if(t1<t0) return prof+2;
  }
}
int readGrad(int prof,int tp,int yp){ //MIN=1000/4000, MAX=1000*256/16
  int grad=0;
  for(int i=0;;i++){
    int t1,y1=readPoint(prof,i,t1);
    int t2,y2=readPoint(prof,i+1,t2);
    if(tp<t1 || t2<t1) break;
    if(yp<y2) continue;
    int dt=t2-t1;
    int a=(y2-y1)*1000/MAX(10,dt);
    if(grad>a) grad=a;
//    if(tp<t2) break;
  }
  return grad;
}
void setPol(int polr,int poli,float& c1,float& c2){
  c1=2*polr;
  c2=polr*polr+poli*poli;
}
void dfpush(float dt,float bf){  //(Q16.20,Q16.8)
  memmove(dfbfn+1,dfbfn,sizeof(dfbfn)-sizeof(dfbfn[0]));
  dfbfn[0]=bf;
}
void prepare(){
  ucmd=revs=cstate=0;
}
uint16_t update(int32_t dtu,int32_t dut8){
  if(dtu==0) return 0;
  int tstamp=micros();
//Measuring section
  float dt=(float)dtu/(1L<<20);  //Q.36=dtu<<16
  wrps=m_2pi/dt;                 //(18)=(28+26)/(36)=(28+26>>16)/(36>>16)
  duty=(float)dut8/256;          //Q.31
  float bn50=PRM_ReadData100x(12);
  auto bnorm=[&](float b){
    float r=1;  //Q.10
    if(b>0) r=bn50/(bn50+b);
    return b*r*100/bn50;
  };
  if(revs==0){
    wmax=wh=wro=wrps;
    bh=m_2pi*(int)dcore::Accel;   //Q.13 (28)>>15
    setPol(PRM_ReadData(10),0,hcoef1,hcoef2);
    setPol(PRM_ReadData(14),0,kcoef1,kcoef2);
    sbfk=0;
    bfn=bfk=bnorm(bh);
    ARRINIT(dfbfn,0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  float bhzp=interp<int>(PRM_ReadData(8),PRM_ReadData(9),100,icorrs);   //Q.23
  float uat=duty*wrps*bhzp*m_inv8pi;   //Q.14 (31+18+23+35)
  int nloop=dtu/1000+1;
  float dtn=dt/nloop;                  //Q.36
  for(int i=1;i<=nloop;i++){
    float wip=interp<float>(wro,wrps,nloop,i);  //Q.18
    float herr=wip-wh;   //Q.22   (18|18)<<4
    float dw=herr*hcoef1+bh-uat;  //Q.13 (22+23)>>1+(13)-(14)>>1
    float db=herr*hcoef2;  //Q.8 (22+17)
    wh+=dw*dtn;    //Q.18 (13+36)
    bh+=db*dtn;    //Q.13 (8+36)
    bfn=bnorm(bh);
    float kerr=bfn-bfk;
    float dk=kerr*kcoef1+sbfk;
    float ds=kerr*kcoef2;
    bfk+=dk*dtn;    //Q.23
    sbfk+=ds*dtn;    //Q.18
  }
  wro=wrps;
  dfpush(dt,bfn);
//Logger
//logger::stage.omega=round(wrps);
  logger::stage.beta=satuate<int>(PRM_ReadData(7)<100? bh:bfn*100,-32768,32767);
  logger::stage.eval=satuate<int>(dcore::RunLevel*20,-128,127);

//accel mode
  int tzero,uzero=readPoint((24),0,tzero);
  ucmd=uzero;
  auto vtrace=[&](int nwin,int nbot,float limd){  //(,,Q.17)
    if(sbfk>0){
      float ymin=dfbfn[0];
      for(int i=1;i<nwin;i++){
        float y1=dfbfn[i];
        if(y1>dfbfn[0]) break;
        if(ymin>y1) ymin=y1;
        float v=(dfbfn[0]-ymin)*(dfbfn[i]-ymin);  //Q.17 (24+24)
        if(icorrl<v && i>nbot) icorrl=MIN(v,limd);
      }
    }
    else{
      icorrz+=icorrl;
      icorrl=0;
    }
    return icorrz+icorrl;
  };
  auto a10n=[](int n){ int d=n/10; n%=10; for(int i=0;i<n;i++) d*=10; return d;};
  switch(cstate){
    case 0:
      cstate=1;
    case 1:
      cstate=2;
    case 2:{
//      if(revs>5 && bh<(int)PRM_ReadData(40)*wmax/10) cstate=3;
      if(revs>5 && bh<(int)PRM_ReadData(40)*SQR(wmax)/10000){
        cstate=3;
        dcore::shift();  //RunLevel =>5
      }
      else{
        if(wmax<PRM_ReadData100x(43)) ucmd=0;
        break;
      }
    }
    case 3:{
      if(dcore::RunLevel>=6){
        cstate=99;
        istamp=dcore::Tmsec;
        icorrd=a10n(PRM_ReadData(19));
        icorrz=icorrl=icorrs=0;
      }
      else dcore::shift();  //RunLevel =>6
      break;
    }
    default:{
      iwovrd=interp<int>(0,100,PRM_ReadData100x(42),wmax);   //override
      int cn1=PRM_ReadData1000x(16)/dtu;
      if(cn1>revs) cn1=revs;
      icorrs=vtrace(cn1,cn1*PRM_ReadData(17)/PRM_ReadData(16),PRM_ReadData(18)*icorrd)/icorrd;
      break;
    }
  }

//steady mode
  int uppro=readProf((32),dcore::Tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zintmax=zinteg=ucmd;
      zzsum=zwsum=zwtmr=0;
    }
    case 100:{
//plant states
      auto bffbk=bfn;
      auto vdfbk=sbfk;
      if(PRM_ReadData(7)>=100) logger::stage.beta=satuate<int>(bfn*100,-32768,32767);
//force control
      auto kfp=1000.0/PRM_ReadData(48);   //Q9
      auto bfthr=interp<float>(PRM_ReadData(50),PRM_ReadData(51),100,icorrs)*wrps/1000;   //Q.23
      auto vdcmd=kfp*(bffbk>bfthr || bffbk<0? satuate<float>(-bffbk,-100,PRM_ReadData(49)):0);
//velocity diff control
      auto vderr=vdcmd-vdfbk;
      auto zerr=satuate<float>(vderr/(PRM_ReadData(56)%100),-100,100);
      auto zgrad=-readGrad((24),dcore::Tmsec,(int)zinteg);
      if(PRM_ReadData(56)>100) zinteg=zintmax*wrps/wmax;
      else zinteg=satuate<float>(zinteg+(zerr<0? zgrad:zgrad*PRM_ReadData(57)/100)*zerr/100*dt,uppro,zintmax);
      auto zcmd=satuate<float>(zinteg+zintmax*zerr*(zerr<0? PRM_ReadData(58):PRM_ReadData(59))/10000,uppro,zintmax);
      if(PRM_ReadData(60)==0) ucmd=zcmd;
      else{
//        auto zmax=(zcmd*PRM_ReadData(61)-(int)PRM_ReadData(63)*(PRM_ReadData(61)-(int)PRM_ReadData(60)))/PRM_ReadData(60);
//        ucmd= zwtmr<PRM_ReadData1000x(60)? MIN(PRM_ReadData(62),zmax):PRM_ReadData(63);
        auto wmax=((int)zinteg-(int)PRM_ReadData(63))*PRM_ReadData(61)*1000/(PRM_ReadData(62)-PRM_ReadData(63)); //as usec
        ucmd= zwtmr<min<int>(PRM_ReadData1000x(60),MAX(1,wmax))? PRM_ReadData(62):PRM_ReadData(63);
        zwtmr+=dtu;
        zwsum+=ucmd;
        zzsum+=zcmd;
        if(zwsum<zzsum || zwtmr>PRM_ReadData1000x(61)) zzsum=zwsum=zwtmr=0;
      }
      if(wrps<PRM_ReadData100x(41)){
        cstate=199;
      }
      switch((PRM_ReadData(7)/10)%10){
        case 1:logger::stage.eval=satuate<int>(zcmd-100,-128,127);break;
        case 2:logger::stage.eval=satuate<int>(zinteg-100,-128,127);break;
        case 3:logger::stage.eval=satuate<int>(zerr,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(icorrs,-128,127);break;
        case 7:logger::stage.eval=satuate<int>(zwtmr/1000,-128,127);break;
      }
      break;
    }
    case 199:
      ucmd=zintmax;
      break;
  }
  if((PRM_ReadData(7)/10)%10==0){
    switch(PRM_ReadData(7)%10){
      case 1:logger::stage.eval=satuate<int>((cstate%100)*20,-128,127); break;
      case 2:logger::stage.eval=satuate<int>((micros()-tstamp)/10,-128,127);break;
      case 3:logger::stage.eval=satuate<int>(ucmd-100,-128,127); break;
      case 4:logger::stage.eval=satuate<int>(sbfk/16,-128,127);break;
      case 5:logger::stage.eval=satuate<int>(bfk,-128,127);break;
    }
  }
  return ucmd*iwovrd/100;
}

} //end of namespace
