#include "Logger.h"
#include "Dcore.h"
//Macros
#define MAX(a,b) ((a)>(b)? a:b)
#define MIN(a,b) ((a)<(b)? a:b)
#define ARRSZ(a) (sizeof(a)/sizeof(a[0]))
#define DOMAIN(x,a,b) ((x)>=(a) && (x)<=(b))

#include <SetTimeout.h>
#include <ServoCAST.h>

uint8_t algor_param[]={
  10,9,253,4,  100,200,100,0,
  170,150,10,15,  0,0,0,0,
  7,15,20,0,  25,5,0,0,
  0,210,18,211,  28,145,42,90,
  62,49,127,29,  188,28,255,29,
  250,10,70,0,  40,50,100,71,
  20,50,30,0,  0,0,0,0,
  0,0,0,0, 0,0,0,0
};

//elapsed time
static uint16_t revs;
//observer vars
static float wmax,wh,bh,hcoef1,hcoef2,bf,wro;
//profile
static uint8_t iflag;
static int16_t ivmax; //duty maximum over the upper profile
static int16_t itbase; //base time
static float ibbase; //bh minimum for every mode
//controls
static uint8_t zflag,zovrd;
static float zinteg;
//table
static uint8_t tbl_index;
//Ocillation analyzer
static int16_t fvalue;
static uint8_t fcemaph;
static void (*ffunc)();

/**************************************************************************/
static int satuate(int val,int lo =0, int hi =255){
  return MIN(hi,MAX(lo,val));
}
static int interp(int y1,int y2,int dx,int w){
  if(w<0) return y1;
  else if(w>dx) return y2;
  else return (y2*w+y1*(dx-w))/dx;
}
static int readTbl4k(int p,int w){
  auto x1=PRM_ReadData(p)<<4;
  auto x2=PRM_ReadData(p+2)<<4;
  uint8_t y1,y2;
  if(w<0) w=0;
  if(w>4095) w=4095;
  tbl_index=0;
  if(w<x1) return PRM_ReadData(p+1);
  while(x2<w && x2>=x1){
    x1=x2;
    tbl_index++;
    p+=2;
    x2=PRM_ReadData(p+2)<<4;
  }
  y1=PRM_ReadData(p+1);
  y2=PRM_ReadData(p+3);
  int dx=x2-x1;
  auto y=interp(y1,y2,dx,w-x1);
  return MAX(0,y);
}
static int readProf(int prof_tbl,int prof_tmsec,uint8_t &idx){
  auto hval=readTbl4k(prof_tbl,prof_tmsec);
  idx=tbl_index;
  return hval;
}
static int readPoint(int prof,int p1,uint16_t &x1){
  int adds=prof+(p1<<1);
  x1=PRM_ReadData(adds)<<4;
  return PRM_ReadData(adds+1);
}
static float readGrad(int prof,int tmsec,int yp){
  if(tmsec>4000) return 0;
  for(int i=0;;i++){
    uint16_t t1,y1=readPoint(prof,i,t1);
    uint16_t t2,y2=readPoint(prof,i+1,t2);
    if(t2<t1) return 0;
    if(y1>=yp && yp>=y2){
      int dt= t2>t1? (int)t2-(int)t1:1;
      float k=((int)y2-(int)y1)*1000.0/dt;
      float ym=k*(tmsec-(int)t1)/1000+y1;
      return yp>ym? k:0;
    }
  }
}
static int readTblN(int p,int b,int n){
  if(b<PRM_ReadData(p)) return PRM_ReadData(p+1);
  n=(n-1)<<1;
  if(b>PRM_ReadData(p+n)) return PRM_ReadData(p+n+1);
  return readTbl4k(p,b<<4);
}
static int minProf(int prof,int range){
  uint16_t t1,val=readPoint(prof,0,t1);
  for(int i=1;i<range;i++){
    uint16_t t1,y1=readPoint(prof,i,t1);
    if(val>y1) val=y1;
  }
  return val;
}
static int maxProf(int prof,int range){
  uint16_t t1,val=readPoint(prof,0,t1);
  for(int i=1;i<range;i++){
    uint16_t t1,y1=readPoint(prof,i,t1);
    if(val<y1) val=y1;
  }
  return val;
}
static void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}
float nonlinf(float f,float fs){ return f>0? fs/(fs+f):1;}
void algor_prepare(){
  revs=iflag=zflag=0;
}
uint16_t algor_update(int32_t dtu,int32_t otu){
  if(dtu==0) return 0;
//Measuring
  auto dt=dtu*1.0e-6;
  auto wrps=2*M_PI/dt;
  if(revs==0){  int val=255;

    wmax=wh=wro=wrps;
    bh=0;
    setPol(PRM_ReadData(5),0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  auto uat=(float)otu/dtu*PRM_ReadData(4)/(8*M_PI); //duty/Tau
  uint8_t nloop=dtu/1000+1;
  if(nloop<2) nloop=2;
  auto dtn=dt/nloop;
  auto bho=bh;
  for(int i=0;i<nloop;i++){
    auto ii=i+1;
    auto wi=(ii*wrps+(nloop-ii)*wro)/nloop;
    auto werr=wi-wh;
    auto db=werr*hcoef2;
    wh=wh+(werr*hcoef1+bh-wi*uat)*dtn;
    bh=bh+db*dtn;
  }
  wro=wrps;
//Logger
// logger::stage.omega=round(wrps);
  logger::stage.beta=satuate(round(bh),-32768,32767);
  switch(PRM_ReadData(3)){
    case 1: logger::stage.eval=satuate(iflag*20,-128,127); break;
    case 4: logger::stage.eval=satuate(fvalue,-128,127); break;
    default: logger::stage.eval=satuate(dcore::RunLevel*20,-128,127); break;
  }

//i-Block: base profile
  uint8_t iprof;
  auto ivmin=readProf((32),dcore::tmsec,iprof);
  switch(iflag){
    case 0:
      iflag=1;
      ivmax=maxProf(24,4);
      ibbase=bh;
      fvalue=fcemaph=0;
      ffunc=NULL;
    case 1:
      if(ibbase<bh) ibbase=bh;
      if(wrps>PRM_ReadData10x(8)){
        iflag=2;
        break;
      }
      else if(dcore::tmsec>50 && bh<(int)PRM_ReadData100x(9)){
        wh=wrps;
        bh=ibbase=0;
        itbase=dcore::tmsec;
        setPol(PRM_ReadData(6),0);
        dcore::shift();  //RunLevel =>4
        logger::mark();
        iflag=4;
        break;
      }
      break;
    case 2:
      if(ibbase<bh) ibbase=bh;
      else if(bh<(int)PRM_ReadData100x(9)){
        ibbase=bh;
        itbase=dcore::tmsec;
        dcore::shift();  //RunLevel =>4
        logger::mark();
        iflag=3;
      }
      break;
    case 3:
      if(ibbase>bh){
        ibbase=bh;
        itbase=dcore::tmsec;
      }
      else if(bh-ibbase>(int)PRM_ReadData100x(10)){
        wh=wrps;
        bh=ibbase=0;
        itbase=dcore::tmsec;
        setPol(PRM_ReadData(6),0);
        logger::mark();
        iflag=4;
      }
      else if(dcore::tmsec-itbase>PRM_ReadData(11)){
        setPol(PRM_ReadData(6),0);
        iflag=4;
      }
      break;
    case 4:
      if(ffunc==NULL){
        ffunc=[](){ //Fourier Transformation
          int t0=millis();
          int rval=logger::rip(PRM_ReadData1000x(17));  //rip data by the time window(usec)
          if(rval<PRM_ReadData(18)) logger::rip(PRM_ReadData(18));  //rip by the data count
          float ft=logger::intensity(PRM_ReadData(19));  //Fourier transform
          float nf1=nonlinf(logger::spread(),(int)PRM_ReadData100x(22));
          float nf2=nonlinf(logger::mean(),(int)PRM_ReadData100x(23));
          fvalue=(int)PRM_ReadData(20)*ft*sqrt(nf1*nf2)/100;
          t0=50-(int)(millis()-t0);
          if(dcore::RunLevel>0) setTimeout.set(ffunc,MAX(20,t0));
          fcemaph++;
        };
        setTimeout.set([](){
          ffunc();
          iflag=5;
        },PRM_ReadData(16)+PRM_ReadData(17));
      }
    case 5:{
      break;
    }
  }

  auto zmax=satuate(ivmax*zovrd/100,0,ivmax);
  auto zcmd=zmax;
  switch(zflag){
    case 0:   //speed is low
      zflag=1;
      zinteg=0;  //integral
    case 1:
      zflag=iflag;
      zovrd=interp(PRM_ReadData(41),100,PRM_ReadData10x(8),wrps);
      zcmd=0;
      break;
    case 2:   //tension > thres
      zflag=iflag;
      zovrd=100;
      zcmd=PRM_ReadData10x(40);   //overrun surpressor in 10usec
      break;
    case 3:   //down trend
      zflag=iflag;
      zcmd=interp(10,zmax,100,PRM_ReadData(42));
      break;
    case 4:
      zflag=iflag;
      zinteg=zmax;
      zcmd=interp(ivmin,zmax,100,PRM_ReadData(43));
    case 5:
      zflag=iflag;
      if(wrps>wmax*(int)PRM_ReadData(48)/100){   //I-control
        float grad=readGrad((24),dcore::tmsec,zinteg);   //I-control gain
        int ki=interp(0,100,(int)PRM_ReadData(50)-(int)PRM_ReadData(49),fvalue-(int)PRM_ReadData(49));  //I-control feedback
        zinteg=zinteg+grad*ki/100*dt;   //update I-control
        if(PRM_ReadData(3)==5) logger::stage.eval=satuate(grad/2,-128,127);
      }
      if(PRM_ReadData(44)>0){   //D-control(sliding mode)
        int fs=PRM_ReadData100x(44);   //nonlinear filter for sliding mode
        float b0=bho*nonlinf(bho,fs)*100/fs;
        float b1=bh*nonlinf(bh,fs)*100/fs;
        float dbh=(b1-b0)/dt;
        if((b1-(int)PRM_ReadData(45))*(int)PRM_ReadData(46)+dbh >0){
          zcmd=MIN(ivmin,zinteg);
        }
        else{
          zcmd=satuate(zinteg+dbh*zinteg*PRM_ReadData(47)/250000,ivmin,zmax);   //dcmd
        }
        if(PRM_ReadData(3)==6) logger::stage.eval=satuate(b1,-128,127);
        else if(PRM_ReadData(3)==7) logger::stage.eval=satuate(dbh/25,-128,127);
      }
      if(PRM_ReadData(52)>0){  //P-control
        float err=fvalue-(int)PRM_ReadData(53);   //P-control error
        auto pcmd=satuate(zinteg-err*zinteg*PRM_ReadData(52)/10000,10,zmax);
        if(zcmd>pcmd) zcmd=pcmd;
      }
      if(wrps<wmax*(int)PRM_ReadData(56)/100){  //touch down decision
        if(fvalue>(int)PRM_ReadData(57)) fcemaph=0;
        else if(fcemaph>=PRM_ReadData(58)) zflag=6;
      }
      else fcemaph=0;
      break;
    case 6:  //touch down brake
      zcmd=satuate(zinteg+zmax*(int)PRM_ReadData(59)/100,10,zmax);
      break;
  }
  return zcmd;
}
