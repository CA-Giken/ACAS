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
  10,9,0,0,  0,0,53,151,     //board option,FW#(HK:10,9..., CNQ:1,5....,SCN:7,10....)
  90,200,70,50,  1,1,0,0,   //observer, differential filter 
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
static float wmax,wh,bh,hcoef1,hcoef2,bfn,wro;
//digital filter
static float dfbfn[100];
#define DFLENGTH (sizeof(dfbfn)/sizeof(dfbfn[0]))

//accel mode
static int16_t itbase; //base time
static float ibbase; //bh minimum for every mode
static float ifdt; //impact F*dt
//PI mode
static float zinteg,zinitial;
static int32_t ztmr;
//Frequency analyse
static float fvalue1,fvalue2;
static void (*ffunc)();
static int ftime;
#define FSAMP 50   //Hz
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

static float dffit(float *p,int nwin,float& k,float &h){  //fit to eqn. as kx+h
  float zi=0,zx=0,zix=0,zi2=0;
  for(int i=0;i<nwin;i++){  //linear regression
    float x=p[i];
    zi+=i;
    zi2+=i*i;
    zx+=x;
    zix+=i*x;
  }
  float a=(nwin*zix-zi*zx)/(nwin*zi2-zi*zi);
  float b=(zx-a*zi)/nwin;
  zi=0;
  for(int i=0;i<nwin;i++){
    float x=p[i];
    float d=x-(b+a*i);
    zi+=SQR(d);
  }
  k=a;
  h=b;
  return zi/nwin;
}

static void dfinit(float x =0){
  for(int i=0;i<DFLENGTH;i++){
    dfbfn[i]=x;
  }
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
  memmove(dfbfn+1,dfbfn,sizeof(dfbfn)-sizeof(dfbfn[0]));
  dfbfn[0]=bfn;
//Logger
//logger::stage.omega=round(wrps);
  logger::stage.beta=satuate<int>(PRM_ReadData(7)<100? bh:bfn*100,-32768,32767);
  switch(PRM_ReadData(7)%10){
    case 1: logger::stage.eval=satuate<int>((cstate%100)*20,-128,127); break;
    case 3: logger::stage.eval=satuate<int>(bfn,-128,127);break;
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
        setPol(PRM_ReadData(10),0);
        cstate=99;
      }
      else{
        if(ibbase>bh){
          ibbase=bh;
          itbase=dcore::tmsec;
        }
        ifdt+=(bh-ibbase)*dt;
      }
    }
  }

//steady mode
  ulpro=readProf((32),dcore::tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zinitial=ucmd;
      zinteg=0;
      ibbase=0;
      for(int i=0,N=satuate<int>((dcore::tmsec-itbase)*1000/dtu,1,DFLENGTH);i<N;i++) ibbase+=dfbfn[i]/N;
      dfinit(ibbase);
      itbase=dcore::tmsec;
      ztmr=0;
      setTimeout.set(ffunc=[](){ //Frequency Analysis
        int t0=millis();
        float fsamp=1.0e6/dcore::interval;
        float buf[DFLENGTH];
        memcpy(buf,dfbfn,sizeof(buf));
        int nwin=satuate<int>(PRM_ReadData1000x(41)/dcore::interval,PRM_ReadData(42),DFLENGTH);
        float a0,b0,f0=dffit(buf,nwin,a0,b0);
        float sum1=0;
        for(int i=0;i<nwin;i++){
          float d=buf[i]-(b0+i*a0);
          sum1+=SQR(d);
        }
        fvalue1=-a0*fsamp;   //differential
        fvalue2=sqrt(sum1/nwin)*2*PRM_ReadData(43)/100;  //distribution

        ftime=millis()-t0;
        t0=1000/FSAMP-ftime;
        if(dcore::RunLevel>0) setTimeout.set(ffunc,MAX(10,t0));
      },0);
      break;
    }
    case 100:{
      int tms=dcore::tmsec-itbase;  //steady mode elapsed time
//digital differentiator
        float vdfbk=(dfbfn[0]-dfbfn[1])/dt;
        int nwin=PRM_ReadData1000x(40)/dtu;
        if(nwin>=3){
          float a0,b0,f0=dffit(dfbfn,nwin,a0,b0);
          vdfbk=-a0/dt;
        }
//velocity diff command
      float zbfn= fabs(bfn)>PRM_ReadData(52)? bfn:fvalue2;
      float vdcmd=(0-zbfn)*PRM_ReadData(48);
//brake command
      float vderr=vdfbk-vdcmd;
      float htcmd=vderr*(vderr>0? PRM_ReadData(49):PRM_ReadData(50))/100;
//vibration control
      int tgrad,zgrad=readGrad((24),umax-zinteg*umax/100,tgrad);   //100% I-control gain
      zinteg=satuate<float>(zinteg-(zgrad<0? htcmd*dt*1000/zgrad:0),0,100);
      float zbase=interp<float>(zinitial,ulpro,100,zinteg);
//disturbance canceller
      float tcan=bh/wrps*PRM_ReadData(51);
//output
      ucmd=satuate<float>(zbase-zbase*(htcmd-tcan)/100,ulpro,zinitial);
//landing detection
      if(wrps<wmax*(int)PRM_ReadData(60)/100){
        if(zbfn<(int)PRM_ReadData(61)){
          if((ztmr+=dtu)>PRM_ReadData1000x(62)) cstate=200;
        }
        else ztmr= ztmr>dtu? ztmr-dtu:0;
      }
      switch((PRM_ReadData(7)/10)%10){
        case 1:logger::stage.eval=satuate<int>(ftime*10,-128,127);break;
        case 4:logger::stage.eval=satuate<int>(zgrad/10,-128,127);break;
        case 5:logger::stage.eval=satuate<int>(vdcmd/10,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(htcmd,-128,127);break;
        case 7:logger::stage.eval=satuate<int>(tcan,-128,127);break;
        case 8:logger::stage.eval=satuate<int>(zbfn,-128,127);break;
        case 9:logger::stage.eval=satuate<int>(zinteg,-128,127);break;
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
