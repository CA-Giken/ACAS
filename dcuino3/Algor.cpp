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
static uint8_t iflag,iprof;
static int16_t ivmax; //duty maximum over the profile
static int16_t itbase; //base time
static float ibbase; //bh minimum for every mode
//controls
static uint8_t zflag,zovrd;
static float zinteg,zhold;
//table
static uint8_t tbl_index;
//Ocillation analyzer
static int16_t fvalue;
static uint8_t fcount;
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
static int readTbl4k(int p,int w,int32_t &dec){
  auto x1=PRM_ReadData(p)<<4;
  auto x2=PRM_ReadData(p+2)<<4;
  uint8_t y1,y2;
  if(w<0) w=0;
  if(w>4095) w=4095;
  tbl_index=0;
  while(x2<w){
    x1=x2;
    tbl_index++;
    p+=2;
    x2=PRM_ReadData(p+2)<<4;
  }
  y1=PRM_ReadData(p+1);
  y2=PRM_ReadData(p+3);
  int dx=x2-x1;
  dec=((int)y2-(int)y1)*1000/dx;
  auto y=interp(y1,y2,dx,w-x1);
  return MAX(0,y);
}
static int readProf(int prof_tbl,int prof_tmsec,uint8_t &idx,int32_t &dec){
  auto hval=readTbl4k(prof_tbl,prof_tmsec,dec);
  idx=tbl_index;
  return hval;
}
static int readProf(int prof_tbl,int idx){
  return PRM_ReadData(prof_tbl+(idx<<1)+1);
}
static int readGrad(int prof,int prof_tmsec,int w){
  int x1=PRM_ReadData(prof)<<4;
  int y1=PRM_ReadData(prof+1);
  int x2=PRM_ReadData(prof+2)<<4;
  int y2=PRM_ReadData(prof+3);
  for(;;){
    if(w<=y1 && w>y2){
      return x2>x1? (y2-y1)*1000/(x2-x1):0;
    }
    else if(x2>4000){
      return 0;
    }
    x1=x2;
    y1=y2;
    prof+=2;
    x2=PRM_ReadData(prof+2)<<4;
    y2=PRM_ReadData(prof+3);
  }
  return 0;
}
static int readTblN(int p,int b,int n){
  if(b<PRM_ReadData(p)) return PRM_ReadData(p+1);
  n=(n-1)<<1;
  if(b>PRM_ReadData(p+n)) return PRM_ReadData(p+n+1);
  int32_t dummy=0;
  return readTbl4k(p,b<<4,dummy);
}
static void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}
float compf(float f,float fs){ return f>0? fs/(fs+f):1;}
void algor_prepare(){
  revs=iprof=iflag=zflag=0;
}
uint16_t algor_update(int32_t dtu,int32_t otu){
  if(dtu==0) return 0;
//Measuring
  auto dt=dtu*1.0e-6;
  auto wrps=2*M_PI/dt;
  if(revs==0){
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
  int32_t igrad;
  auto ivalue=readProf((24),dcore::tmsec,iprof,igrad);
  switch(iflag){
    case 0:
      iflag=1;
      ivmax=ivalue;
      ibbase=bh;
      fvalue=fcount=0;
      ffunc=NULL;
    case 1:
      if(ivmax<ivalue) ivmax=ivalue;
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
      if(ivmax<ivalue) ivmax=ivalue;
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
      if(ivmax<ivalue) ivmax=ivalue;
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
      else if(dcore::tmsec-itbase>PRM_ReadData10x(11)){
        setPol(PRM_ReadData(6),0);
        iflag=4;
      }
      break;
    case 4:
      if(fcount<PRM_ReadData(18)) fcount++;
      else if(ffunc==NULL){
        ffunc=[](){
          int t0=millis();
          int rval=logger::rip(PRM_ReadData10000x(16));  //rip data by the time window(usec)
          if(rval<PRM_ReadData(18)) logger::rip(PRM_ReadData(18));  //rip by the minimum data count
          rval=logger::spread();  //value range of ripped data
          int kf=PRM_ReadData(17);
          float f1=logger::intensity(kf/10);
          int kr=kf%10;
          if(kr>0){
            float f2=logger::intensity(kf/10+1);
            f1=(f1*(10-kr)+f2*kr)/10;
          }
          rval=PRM_ReadData(20)*compf(rval,PRM_ReadData100x(21));
          fvalue=f1*rval/10;
          t0=50-(int)(millis()-t0);
          if(dcore::RunLevel>0) setTimeout.set(ffunc,MAX(20,t0));
        };
        setTimeout.set([](){
          ffunc();
          iflag=5;
        },0);
      }
    case 5:{
      break;
    }
  }

  int zmax=satuate(ivmax*zovrd/100,0,ivmax);
  int zmin=readProf((24),7);
  int zcmd=zmax;
  switch(zflag){
    case 0:   //speed is low
      zflag=1;
      zinteg=zhold=0;  //integral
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
      zcmd=satuate(zcmd,zmin,ivalue);
      break;
    case 4:
      zinteg=satuate(zmax,zmin,ivalue);
      zcmd=zmax-zmax*(int)PRM_ReadData(42)/100;
      zflag=iflag;
      break;
    case 5:
    case 6:{
      int wth=wmax*(int)PRM_ReadData(44)/100;
      if((PRM_ReadData(44)&1)==0 || wrps>wth){
        zinteg+=(zinteg<ivalue? igrad*zinteg/ivalue : readGrad((24),dcore::tmsec,zinteg))*satuate(fvalue,0,100)/100*dt;
      }
      if(wrps>wth) zhold=zinteg;
      int fp=satuate((fvalue-(int)PRM_ReadData(45))*(int)PRM_ReadData(46)/100,-100,PRM_ReadData(47));
      float zp=zinteg-(fp>0? zinteg:zhold)*fp/100;
      if(PRM_ReadData(47)&1){
        int zflr=zmax-zmax*(int)PRM_ReadData(47)/100;
        zcmd=satuate(zp,MIN(zflr,zinteg),zmax);
      }
      else zcmd=satuate(zp,10,zmax);
      int fs=PRM_ReadData100x(48);
      float b0=bho*compf(bho,fs)*100/fs;
      float b1=bh*compf(bh,fs)*100/fs;
      float dbh=(b1-b0)/dt;
      if((b1-(int)PRM_ReadData(49))*(int)PRM_ReadData(50)+dbh >0){  //sliding mode
        if(zcmd>zmin) zcmd=zmin;
      }
      switch(PRM_ReadData(3)){
        case 5:logger::stage.eval=satuate(fp,-128,127);break;
        case 6:logger::stage.eval=satuate(b1,-128,127);break;
      }
      zflag=iflag;
      break;
    }
  }
  return zcmd;
}
