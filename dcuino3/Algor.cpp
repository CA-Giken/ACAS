#include "Logger.h"
#include "Dcore.h"
//Macros
#define MAX(a,b) ((a)>(b)? a:b)
#define MIN(a,b) ((a)<(b)? a:b)
#define SQR(a) ((a)*(a))
#define DOMAIN(x,a,b) ((x)>=(a) && (x)<=(b))

#include <SetTimeout.h>
#include <ServoCAST.h>

uint8_t algor_param[]={
  10,9,53,44,  100,9,0,0,     //board option,FW#(HK:10,9..., CNQ:1,5....,SCN:7,10....)
  90,200,70,0,  30,10,3,20,   //observer, differential filter 
  170,150,10,150, 150,10,100,0, //accel. mode
  0,235,5,148, 13,68,31,0,      //profile #1
  18,34,69,30,  142,30,255,44,  //profile #2
  20,20,50,50,  1,10,5,50,      //steady mode common,stop detection
  40,50,70,0, 0,0,0,0,          //upper phase plane
  20,50,200,40, 0,0,0,0,        //lower phase plane
};

//elapsed time
static uint16_t revs;
static uint16_t cstate;   //control state
//observer vars
static float wmax,wh,bh,hcoef1,hcoef2,bfn,dbfn,wro;
//digital filter
static float dfbuf[50];
#define DFLENGTH (sizeof(dfbuf)/sizeof(dfbuf[0]))
//accel mode
static int16_t itbase; //base time
static float ibbase; //bh minimum for every mode
static float ifdt; //impact F*dt
//PI mode
static float zinteg;
static int32_t ztmr;
//Frequency analyse
static float fdern,fderp,fbal;
static int ftime;
static void (*ffunc)();
#define FSAMP 20   //msec
//controls
static int umax,ulpro;

/**************************************************************************/
template <typename data_t> static data_t satuate(data_t val,int lo =0,int hi =255){
  return MIN(hi,MAX(lo,val));
}
template <typename data_t> static data_t interp(data_t y1,data_t y2,data_t dx,data_t w){
  if(w<0 || dx==0) return y1;
  else if(w>=dx) return y2;
  else return (y2*w+y1*(dx-w))/dx;
}
template <typename data_t> void swap(data_t& a,data_t& b){ data_t c=a; a=b; b=c; }
static int readTbl4k(int p,int w){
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
static int readProf(int prof_tbl,int prof_tmsec){
  auto hval=readTbl4k(prof_tbl,prof_tmsec);
  return hval;
}
static int readPoint(int prof,int p1,int &x1){
  int adds=prof+(p1<<1);
  x1=PRM_ReadData(adds)<<4;
  return PRM_ReadData(adds+1);
}
static int readGrad(int prof,int yp,int &xp){ //MIN=1000/4000, MAX=1000*256/16
  for(int i=0;;i++){
    int t1,y1=readPoint(prof,i,t1);
    int t2,y2=readPoint(prof,i+1,t2);
    if(t2<t1){ xp=t1; return 0;}
    if(yp>y1) yp=y1;
    if(y1>=yp && yp>=y2){
      xp=interp<int>(t1,t2,y1-y2,y1-yp);
      int dt=t2-t1;
      return (y2-y1)*1000/MAX(10,dt);
    }
  }
}
static int readTblN(int p,int b,int n){
  if(b<PRM_ReadData(p)) return PRM_ReadData(p+1);
  n=(n-1)<<1;
  if(b>PRM_ReadData(p+n)) return PRM_ReadData(p+n+1);
  return readTbl4k(p,b<<4);
}
static void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}
static float nonlinf(float f,float fs){ return f>0? fs/(fs+f):1;}
void algor_prepare(){
  revs=cstate=0;
}

static int dfclip(float *p,int nwin,int offset,int ntip,float th,float& wght,float& cog,float& k){
  if(ntip<3) ntip=3;
  float zi=0,zx=0,zix=0,zi2=0;
  for(int i=offset,n=offset+ntip;i<n;i++){  //linear regression
    float x=p[i];
    zi+=i;
    zi2+=i*i;
    zx+=x;
    zix+=i*x;
  }
  float a=(ntip*zix-zi*zx)/(ntip*zi2-zi*zi);
  float b=(zx-a*zi)/ntip;
  zi=0;
  int nfit=0,nwgh=0,ncog=0,nw0= wght==0? nwin/2: wght>0? 0: nwin;
  for(int i=0;i<nwin;i++){
    float x=p[i];
    int wi=abs(i-nw0);
    zi+=wi;
    if(fabs(x-(b+a*i))<th){
      nfit++;
      nwgh+=wi;
      ncog+=i;
    }
  }
  k=a;
  wght=nwgh/zi;
  cog=(float)ncog/nfit;
  return nfit;
}
static void dfinit(){
  memset(dfbuf,0,sizeof(dfbuf));
}

uint16_t algor_update(int32_t dtu,int32_t otu){
  if(dtu==0) return 0;
  auto tstamp=(int)micros();
//Measuring section
  auto dt=dtu*1.0e-6;
  auto wrps=2*M_PI/dt;
  if(revs==0){
    wmax=wh=wro=wrps;
    bh=0;
    setPol(PRM_ReadData(9),0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  auto uat=(float)otu/dtu*PRM_ReadData(8)/(8*M_PI); //zero adjust
  auto nloop=(int)dtu/1000+1;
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

  float bn2=PRM_ReadData100x(11);    //Non-linear compensation
  auto bnorm=[&](float b){
    return b*nonlinf(b,bn2)*100/bn2;
  };
  bfn=bnorm(bh);
  dbfn=(bfn-bnorm(bho))/dt;
  memmove(dfbuf+1,dfbuf,sizeof(dfbuf)-sizeof(dfbuf[0]));
  dfbuf[0]=bfn;
//Logger
//logger::stage.omega=round(wrps);
  logger::stage.beta=satuate<int>(PRM_ReadData(7)<100? bh:bfn*100,-32768,32767);
  switch(PRM_ReadData(7)%10){
    case 1: logger::stage.eval=satuate<int>((cstate%100)*20,-128,127); break;
    case 3: logger::stage.eval=satuate<int>(bfn,-128,127);break;
    case 4: logger::stage.eval=satuate<int>(dbfn/10,-128,127); break;
    default: logger::stage.eval=satuate<int>(dcore::RunLevel*20,-128,127); break;
  }

//accel mode
  int thzero;
  umax=readPoint((24),0,thzero);
  int ucmd=umax*interp<int>(PRM_ReadData(21),100,PRM_ReadData10x(16),wmax)/100;   //duty command
  switch(cstate){
    case 0:{ //enter to accel. state
      cstate=1;
      ibbase=bh;
      ifdt=0;
      dfinit();
    }
    case 1:{
      if(wrps>PRM_ReadData10x(16)){
        ibbase=bh;
        cstate=2;
      }
      else if(dcore::tmsec>50 && bh<(int)PRM_ReadData100x(17)){
        wh=wrps;
        bfn=dbfn=bh=ibbase=0;
        itbase=dcore::tmsec;
        setPol(PRM_ReadData(10),0);
        dcore::shift();  //RunLevel =>4
        cstate=99;
        break;
      }
      else{
        ucmd=0;
        break;
      }
    }
    case 2:{
      if(bh<(int)PRM_ReadData100x(17)){
        ibbase=bh;
        itbase=dcore::tmsec;
        ifdt=0;
        dcore::shift();  //RunLevel =>4
        cstate=3;
      }
      else{
        ucmd=PRM_ReadData10x(20);   //overrun surpressor in 10usec
        break;
      }
    }
    case 3:{
      if(dcore::tmsec-itbase>PRM_ReadData(19)){
        setPol(PRM_ReadData(10),0);
        cstate=99;
      }
      else if(ifdt>(int)PRM_ReadData(18)){
        itbase=dcore::tmsec;
        wh=wrps;
        bfn=dbfn=bh=0;
        setPol(PRM_ReadData(10),0);
        cstate=99;
      }
      else{
        if(ibbase>bh) ibbase=bh;
        ifdt+=(bh-ibbase)*dt;
      }
    }
  }

//steady mode
  ulpro=readProf((32),dcore::tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zinteg=ucmd;
      ibbase=bfn;
      itbase=dcore::tmsec;
      ztmr=0;
      dfinit();
      setTimeout.set(ffunc=[](){ //Frequency Analysis
        int t0=millis();
        int tms=dcore::tmsec-itbase;
        int nwin=satuate<int>(PRM_ReadData1000x(40)/dcore::interval,PRM_ReadData(41),DFLENGTH);
        float buf[DFLENGTH];
        memcpy(buf,dfbuf,sizeof(buf));
        float th=0.5*PRM_ReadData(42);
        int ncap=nwin*PRM_ReadData(43)/100;
//clipping short trends
        float wgtn=1,wgtp=1;
        float dern=0,derp=0;
        float cogn=0,cogp=0;
        int fitn=0,fitp=0;
        for(int i=0,n=nwin-ncap;i<n;i++){
          float wgt,cog,a;
          int fit=dfclip(buf,nwin,i,ncap,th,wgt=PRM_ReadData(47),cog,a)*100/nwin; //wgt means weight alignment as (1)upward (-1)downward (0)symmetry
          if(fit<PRM_ReadData(43)) continue;
          float w1=nonlinf(fit-(int)PRM_ReadData(43),PRM_ReadData(44));
          float nrang=PRM_ReadData(47)? nwin:(float)nwin/2;
          float nzero=nwin-nrang;
          float w2=interp<float>(1000000,10000*PRM_ReadData(45),nrang,fabs(cog-nzero));
          a=-a*w1*w2;
          if(a>0){
            if(wgtp>wgt){
              wgtp=wgt;
              derp=a;
              cogp=cog;
              fitp=fit;
            }
          }
          else{
            if(wgtn>wgt){
              wgtn=wgt;
              dern=a;
              cogn=cog;
              fitn=fit;
            }
          }
        }
        fdern=dern/dcore::interval;
        fderp=derp/dcore::interval;
        fbal=fitp-fitn;
        if(cogp<cogn){ //correct +/- unbalanciing
          fderp*=nonlinf(fabs(fbal),PRM_ReadData(46));
        }
        else{
          fdern*=nonlinf(fabs(fbal),PRM_ReadData(46));
        }

        ftime=millis()-t0;
        t0=FSAMP-ftime;
        if(dcore::RunLevel>0) setTimeout.set(ffunc,MAX(10,t0));
      },0);
    }
    case 100:{
      int tms=dcore::tmsec-itbase;  //steady mode elapsed time
//Err
      auto ffbk=(fderp-fdern)*PRM_ReadData(48)/100;
//I control
      if(tms>PRM_ReadData(52) && PRM_ReadData(53)>0){   //I-control
        int tgrad,zgrad=readGrad((24),zinteg,tgrad);   //100% I-control gain
        auto ci=interp<float>(0,zgrad,PRM_ReadData(53),ffbk);
        zinteg=satuate<float>(zinteg+ci*dt,ulpro,umax);
      }
//Feedback
//      int th3,uh3=readPoint((24),3,th3);
      float bfbk=MAX(0,bfn)*PRM_ReadData(50)/100;
      ucmd=satuate<float>(zinteg-zinteg*(ffbk-bfbk)/100,ulpro,zinteg);
//Stopping detection
      if(wrps<wmax*(int)PRM_ReadData(60)/100){
        if(ffbk<(int)PRM_ReadData(61)){
          if((ztmr+=dtu)>PRM_ReadData1000x(62)) cstate=200;
        }
        else ztmr= ztmr>dtu? ztmr-dtu:0;
      }
      switch((PRM_ReadData(7)/10)%10){
        case 1:logger::stage.eval=satuate<int>(ftime*10,-128,127);break;
        case 5:logger::stage.eval=satuate<int>(ffbk,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(fdern,-128,127);break;
        case 7:logger::stage.eval=satuate<int>(fderp,-128,127);break;
        case 8:logger::stage.eval=satuate<int>(fbal,-128,127);break;
      }
      break;
    }
    case 200:
      ucmd=umax;
      break;
  }
  switch(PRM_ReadData(7)%10){
    case 5: logger::stage.eval=satuate<int>((micros()-tstamp)/10,-128,127); break;
  }
  return ucmd;
}
