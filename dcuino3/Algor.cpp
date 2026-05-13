#include "Logger.h"
#include "Dcore.h"
//Macros
#define MAX(a,b) ((a)>(b)? a:b)
#define MIN(a,b) ((a)<(b)? a:b)
#define SQR(a) ((a)*(a))
#define DOMAIN(x,a,b) ((x)>=(a) && (x)<=(b))
#define M_2Pi (2*M_PI)

#include <SetTimeout.h>
#include <ServoCAST.h>

uint8_t algor_param[]={
//  10,9,0,0,  0,0,53,151,     //board option,FW#(HK:10,9..., CNQ:1,5....,SCN:7,10....)
  8,5,0,0,  0,0,53,151,     //board option,FW#(HK:10,9..., CNQ:1,5....,SCN:7,10....)
  90,30,200,100, 80,1,0,0,   //observer, differential filter 
  170,150,30,50, 150,10,0,0, //accel. mode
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
#define DFLENGTH 50
static float dfbfn[DFLENGTH];
static float dfdt[DFLENGTH];

//accel mode
static int16_t itbase; //base time
static uint32_t ifdt; //debounce
//PI mode
static float zinteg,zinitial,zbref;
static int32_t ztmr;
//f-zero tracer
static int fznum;
static float fzvar,fzvar2;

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
static int readGrad(int prof,int yp,int &tp){ //MIN=1000/4000, MAX=1000*256/16
  int grad=0;
  for(int i=0;;i++){
    int t1,y1=readPoint(prof,i,t1);
    int t2,y2=readPoint(prof,i+1,t2);
    if(t2<t1 || y2>=y1){ tp=t1; return grad;}
    int dt=t2-t1;
    grad=(y2-y1)*1000/MAX(10,dt);
    if(yp>y1) yp=y1;
    if(y1>=yp && yp>=y2){
      tp=interp<int>(t1,t2,y1-y2,y1-yp);
      return grad;
    }
  }
}
static void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}
static float nonlinf(float f,float fs){ return f>0? fs/(fs+f):1;}
void algor_prepare(){
  revs=cstate=0;
}

static float dffit(int nwin,float& k,float &h,int Nmin=3,float lwr=-100,float upr=100){  //fit to eqn. as kx+h
  float zx=0,zy=0,zy2=0,zxy=0,zx2=0;
  int N=0;
  float x=0;
  for(int i=0;i<nwin;x+=dfdt[i++]){  //linear regression
    float y=dfbfn[i];
    if(y<lwr || y>upr) continue;
    N++;
    zx+=x;
    zx2+=SQR(x);
    zy+=y;
    zy2+=SQR(y);
    zxy+=x*y;
  }
  if(N<Nmin) return -1;
  float a=(N*zxy-zx*zy)/(N*zx2-zx*zx);
  float b=(zy-a*zx)/N;
  k=a;
  h=b;
  return (zy2 -2*a*zxy -2*b*zy +SQR(a)*zx2 +2*a*b*zx)/N +SQR(b);  //=sigma^2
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
  auto wrps=M_2Pi/dt;
  if(revs==0){
    wmax=wh=wro=wrps;
    bh=dcore::Accel*M_2Pi;
    setPol(PRM_ReadData(9),0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  auto uat=(float)otu/dtu*PRM_ReadData(8)/(4*M_2Pi); //zero adjust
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
  memmove(dfdt+1,dfdt,sizeof(dfdt)-sizeof(dfdt[0]));
  dfdt[0]=dt;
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
  int ucmd=umax*interp<int>(PRM_ReadData(21),100,PRM_ReadData100x(20),wmax)/100;   //duty command
  switch(cstate){
    case 0:{ //enter to accel. state
      cstate=1;
      dfinit();
    }
    case 1:
      cstate=2;
    case 2:{
      if(revs>PRM_ReadData(16) && bh<(int)PRM_ReadData(17)*wmax/10){
        itbase=dcore::Tmsec;
        ifdt=0;
        dcore::shift();  //RunLevel =>4
        cstate=3;
      }
      else if(wmax<PRM_ReadData100x(22)) ucmd=0;
//      else{
//        ucmd=PRM_ReadData10x(22);   //overrun surpressor in 10usec
//      }
      break;
    }
    case 3:{
      if(dcore::Tmsec-itbase>interp<int>(0,PRM_ReadData(18),PRM_ReadData100x(19),wmax)){
        setPol(PRM_ReadData(10),0);
        dcore::shift();  //RunLevel =>6
        cstate=99;
      }
    }
  }

//steady mode
  ulpro=readProf((26),dcore::Tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zinitial=zinteg=MAX(ulpro,ucmd);
      itbase=dcore::Tmsec;
      fzvar=fzvar2=fznum=ztmr=0;
    }
    case 100:{
      int tms=dcore::Tmsec-itbase;  //steady mode elapsed time
      auto ffunc=[&](){
        int nwin=satuate<int>(PRM_ReadData1000x(41)/dtu,5,DFLENGTH);
        int max=PRM_ReadData(42);
        int min=-(int)PRM_ReadData(43);
        int N=0;
        float sum=0,sum2=0;
        for(int i=0;i<nwin;i++){
          float y=dfbfn[i];
          if(min<y && y<max){
            sum+=y;
            sum2=SQR(y);
            N++;
          }
        }
        if(N < nwin*PRM_ReadData(44)/100) return dfbfn[0];
        sum=sum/N;   //average
        sum2=sum2/N-SQR(sum);  //sigma^2
        if(9*sum2 > SQR((int)PRM_ReadData(45))) return dfbfn[0];
        return dfbfn[0]-sum;
      };
//digital differentiator
      float vdfbk=(dfbfn[0]-dfbfn[1])/dt;
      float a0,b0,f0=dffit(PRM_ReadData1000x(40)/dtu,a0,b0);
      if(f0>=0) vdfbk=-a0;
//force control
      float bffbk=dfbfn[0];
      int wbfw=PRM_ReadData100x(53)-(int)PRM_ReadData100x(52);
      int wbfx=(int)wrps-(int)PRM_ReadData100x(52);
      float kbf=interp<int>(PRM_ReadData(48),PRM_ReadData(49),wbfw,wbfx); //Force gain
      zbref=interp<float>(PRM_ReadData(50),PRM_ReadData(51),wbfw,wbfx);
      if(bfn<PRM_ReadData(42)){
        if(tms>PRM_ReadData(41)) bffbk=ffunc();
      }
      if(PRM_ReadData(7)>=100) logger::stage.beta=satuate<int>(bffbk*100,-32768,32767);
      float vdcmd=(zbref-bffbk)*kbf;  //Force P-control
//velocity diff control
      float vderr=vdcmd-vdfbk;
      float zpcmd=satuate<float>(vderr*PRM_ReadData(56)/1000,-100,PRM_ReadData(57));  //V-diff P-control
      float zicmd=satuate<float>(vderr*PRM_ReadData(58)/1000,-(int)PRM_ReadData10x(59),PRM_ReadData10x(60));  //V-diff I-control
      if(tms>PRM_ReadData(61)){
        zinteg=satuate<float>(zinteg+zinteg*zicmd/10*dt,ulpro,zinitial);   //V-diff I-control
      }
//canceller
      float zdcan=MAX(0,bh)/wrps*PRM_ReadData(62);    //duty cmd by disturbance canceller
//output
      ucmd=satuate<float>(zinteg+zinteg*zpcmd/100,ulpro,zinitial);
      ucmd=satuate<float>(ucmd+zdcan,ulpro,zinitial);
//landing detection
/*      if(wrps<wmax*(int)PRM_ReadData(60)/100){
        if(bffbk<0){
          if((ztmr+=dtu)>PRM_ReadData1000x(61)) cstate=200;
        }
        else ztmr= ztmr>dtu? ztmr-dtu:0;
      }*/
      switch((PRM_ReadData(7)/10)%10){
        case 1:logger::stage.eval=satuate<int>((micros()-tstamp)/10,-128,127);break;
        case 3:logger::stage.eval=satuate<int>(vdcmd/100,-128,127);break;
        case 4:logger::stage.eval=satuate<int>(vdfbk/100,-128,127);break;
        case 5:logger::stage.eval=satuate<int>(vderr/100,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(zpcmd,-128,127);break;
        case 7:logger::stage.eval=satuate<int>(zicmd,-128,127);break;
        case 8:logger::stage.eval=satuate<int>(zdcan,-128,127);break;
        case 9:logger::stage.eval=satuate<int>(zbref,-128,127);break;
      }
      break;
    }
    case 200:
      ucmd=umax;
      break;
  }
  return ucmd; 
}
