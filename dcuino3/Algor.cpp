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
  7,10,253,4,  100,200,70,0,
  200,150,10,15,  35,63,30,0,
  8,10,13,17,  200,0,100,0,
  0,210,24,211,  35,145,51,90,
  72,49,103,29,  188,28,255,29,
  250,10,0,0,  70,60,70,0,
  10,25,0,0,  100,0,0,0,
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
static float ilngamm; //log gamma
static uint32_t itugamm; //elapsed gamma time in usec
static float idegamm; //gamma derivative
//controls
static uint8_t zflag,zovrd;
static float zinteg;
//table
static uint8_t tbl_index;
//Ocillation analyzer
static int16_t fvalue;
static void (*ffunc)();
static int16_t fgain;
static int16_t fprom;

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
static void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}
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
  uint8_t nloop=dtu/500;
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
  float dbh=(bh-bho)/dt;
//Logger
// logger::stage.omega=round(wrps);
  logger::stage.beta=satuate(round(bh),-32768,32767);
  switch(PRM_ReadData(3)){
    case 1: logger::stage.eval=satuate(iflag*20,0,255); break;
    case 4: logger::stage.eval=satuate(fvalue,0,255); break;
    case 5: logger::stage.eval=satuate(fgain,0,255); break;
    case 6: logger::stage.eval=satuate(fprom,0,255); break;
    default: logger::stage.eval=satuate(dcore::RunLevel*20,0,255); break;
  }

//i-Block: base profile
  int32_t igrad;
  auto ivalue=readProf((24),dcore::tmsec,iprof,igrad);
  int sigma=0;
  switch(iflag){
    case 0:
      iflag=1;
      ivmax=ivalue;
      ibbase=bh;
      ilngamm=itugamm=0;
      idegamm=1;
      fvalue=0;
      fgain=fprom=0;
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
      if(ffunc==NULL){
        ffunc=[](){
          int t0=millis();
          float fmax=0;
          int kf=PRM_ReadData(19);
          float a1=PRM_ReadData(21);
          float a2=a1*a1;
          int af=PRM_ReadData(22);
          auto weight=[=](float p){
            return af? a2/(a2+p*p):a1/(a1+p);
          };
          for(int i=16;i<19;i++){
            int w=PRM_ReadData10000x(i);
            if(w==0) break;
            float f=logger::analyze(w/idegamm,kf);
            float p=logger::spread/50;
            float g=PRM_ReadData(20)*weight(p);
            f*=g/100;
            if(fmax<f){
              fmax=f;
              fprom=p;
              fgain=g;
            }
          }
          fvalue=fmax;
          t0=50-(int)(millis()-t0);
          if(dcore::RunLevel>0) setTimeout.set(ffunc,MAX(20,t0));
        };
        setTimeout.set([](){
          ffunc();
          int n2=PRM_ReadData10x(23);
          if(n2>0) ilngamm=-0.693/n2;  //-0.693=log(0.5)
          iflag=5;
        },100);
      }
    case 5:{
      int bref=PRM_ReadData100x(14);
      sigma= (bh-bref)+PRM_ReadData(13)*dbh/wrps >0;
/*      if(ibbase<bh){
        ibbase=bh;
        itbase=dcore::tmsec;
        int td=PRM_ReadData10x(22);
        ibdecay=ibbase/td/td;
      }
      else{
        int td=PRM_ReadData10x(22);
        int te=dcore::tmsec-itbase;
        ibbase=ibdecay*(td*td-te*te);
        if(ibbase<0) ibbase=0;
      }
      fgain=PRM_ReadData(20)*satuate(100-ibbase/PRM_ReadData(21),0,100)/100;*/
      idegamm+=ilngamm*idegamm;
      itugamm+=dtu*idegamm;
      if(PRM_ReadData(3)==10) logger::stage.eval=satuate(itugamm/10000,0,255);
      break;
    }
  }

  int zmax=satuate(ivmax*zovrd/100,0,ivmax);
  int zmin=readProf((24),7);
  int zcmd=zmax;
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
      zcmd=satuate(zcmd,zmin,ivalue);
      break;
    case 4:
      zinteg=satuate(zcmd,zmin,ivalue);
    case 5:
    case 6:{
      int ki=satuate(fvalue,0,100);
      zinteg+=(zinteg<ivalue? igrad*zinteg/ivalue : readGrad((24),dcore::tmsec,zinteg))*ki/100*dt;
      if(sigma){
        zcmd=satuate(zinteg*(100-PRM_ReadData(46))/100,zmin,zmax);
      }
      else{
        int kp1=satuate(bh/50*(int)PRM_ReadData(44)/100,0,PRM_ReadData(46));
        int kp2=satuate(fvalue*(int)PRM_ReadData(45)/100,0,PRM_ReadData(46));
        int cp=zinteg*MAX(kp1,kp2)/100;  //P control
        int pi=PRM_ReadData1000x(42)/2;  //dithering period as 10usec
        int amp=PRM_ReadData(43);  //dithering amplitude
        auto msin=[&](int t10us){
          int w2=t10us%pi;
          int y=amp*4*w2*(w2-pi)/pi/pi;
          return ((t10us/pi)&1)? y:-y;
        };
        int cd=zmax*msin(itugamm/10)/100;
        zcmd=satuate(zinteg-(cd>=0? MAX(cp,cd):cp+cd),10,245);
      }
      zflag=iflag;
      break;
    }
  }
  return zcmd;
}
