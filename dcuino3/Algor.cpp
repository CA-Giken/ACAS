//Macros
#define MAX(a,b) ((a)>(b)? a:b)
#define MIN(a,b) ((a)<(b)? a:b)
#define SQR(a) ((a)*(a))
#define CUB(a) ((a)*(a)*(a))
#define DOMAIN(x,a,b) ((x)>=(a) && (x)<=(b))
#define M_2Pi (2*M_PI)
#define ARRSZ(var) (sizeof(var)/sizeof(var[0]))
#define LSBSEL(sig,x,y) (((sig)&1)? x:y)

#ifndef UNITTEST

#include <SetTimeout.h>
#include <ServoCAST.h>
#include "Logger.h"
#include "Dcore.h"

#endif

namespace algor{
uint8_t param[]={
  10,9,0,0,  0,0,3,191,
  90,140,100,80, 30,0,30,130,
  1,0,0,0, 0,0,0,0, // board info
  7,171,13,108, 22,69,37,25,      //profile #1
  2,35,134,26,  191,30,255,44,  //profile #2
  150,100,17,35,  0,0,0,0,      //steady mode common,stop detection
  70,0,50,20, 60,100,0,0,          //upper phase plane
  50,10,40,0, 0,0,22,0,        //lower phase plane
};

//elapsed time
uint16_t revs;
uint16_t cstate;   //control state
uint16_t ucmd;
//observer vars
float wh,bh,hcoef1,hcoef2,bfn,wro,bhzp;
uint16_t wmax;
//digital filter
#define DFLENGTH 60
float dfbfn[DFLENGTH];
float dfdt[DFLENGTH];

//accel mode
uint16_t ioride;
uint16_t idfwin;
float idfder;
uint32_t istamp;
float ipeak,ipeaks;
uint32_t ipeakt;
uint16_t ipeakr;
//PI mode
float zinteg,zinitial,zfref;
uint32_t zvdth;
//f-zero tracer


/**************************************************************************/
template <typename data_t> static data_t satuate(data_t val,data_t lo,data_t hi){
  return MIN(hi,MAX(lo,val));
}
template <typename data_t> static data_t interp(data_t y1,data_t y2,data_t dx,data_t w){
  if(w<0 || dx==0) return y1;
  else if(w>=dx) return y2;
  else return (y2*w+y1*(dx-w))/dx;
}
template <typename data_t> void swap(data_t& a,data_t& b){ data_t c=a; a=b; b=c; }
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
int readGrad(int prof,int yp){ //MIN=1000/4000, MAX=1000*256/16
  int grad=0;
  for(int i=0;;i++){
    int t1,y1=readPoint(prof,i,t1);
    int t2,y2=readPoint(prof,i+1,t2);
    if(t2<t1 || y2>=y1) return grad;
    int dt=t2-t1;
    grad=(y2-y1)*1000/MAX(10,dt);
    if(yp>y1) yp=y1;
    if(y1>=yp && yp>=y2) return grad;
  }
}
void setPol(float polr,float poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}

float dfder(int nwin,int offset =0){  //fit to eqn. as kx+h
  if(nwin<3){
    if(nwin==2) return (dfbfn[offset+1]-dfbfn[offset])/dfdt[offset];
    else return 0;
  }
  float zx=0,zy=0,zy2=0,zxy=0,zx2=0,x=0;
  for(int i=offset,n=offset+nwin;i<n;x+=dfdt[i++]){  //linear regression
    float y=dfbfn[i];
    zx+=x;
    zx2+=SQR(x);
    zy+=y;
    zy2+=SQR(y);
    zxy+=x*y;
  }
  float a=(nwin*zxy-zx*zy)/(nwin*zx2-zx*zx);
  return a;
//  float b=(zy-a*zx)/nwin;
//  return (zy2 -2*a*zxy -2*b*zy +SQR(a)*zx2 +2*a*b*zx)/N +SQR(b);  //=sigma^2
}
float dfeval(int nwin,float a){
  if(nwin<=2) return 0;
  float x0=dfdt[0];
  float y0=dfbfn[0];
  float sum=0;
  for(int i=1;i<nwin;i++){
    float y=dfbfn[i];
    float d=(y-y0)/x0-a;
    sum+=SQR(d);
    x0=dfdt[i];
    y0=y;
  }
  return sum/(nwin-1);
}

void dfinit(float x =0){
  for(int i=0;i<DFLENGTH;i++){
    dfbfn[i]=x;
    dfdt[i]=0.01;
  }
}

void prepare(){
  ucmd=revs=cstate=0;
}
uint16_t update(int32_t dtu,int32_t otu){
  if(dtu==0) return 0;
  int tstamp=micros();
//Measuring section
  float dt=dtu*0.95367431640625e-6;
  float wrps=M_2Pi/dt;
  if(revs==0){
    wmax=wh=wro=wrps;
    bh=dcore::Accel*M_2Pi;
    bhzp=PRM_ReadData(8);
    setPol(PRM_ReadData(9),0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  float uat=(PRM_ReadData(6)>10? (float)ucmd/256:(float)otu/dtu)*bhzp/(4*M_2Pi); //zero adjust
  int nloop=dtu/1000+1;
  float dtn=dt/nloop;
  float bho=bh;
  for(int i=1;i<=nloop;i++){
    float wi=interp<float>(wro,wrps,nloop,i);
    float werr=wi-wh;
    float db=werr*hcoef2;
    wh=wh+(werr*hcoef1+bh-wi*uat)*dtn;
    bh=bh+db*dtn;
  }
  wro=wrps;

  float bn2=PRM_ReadData100x(11);    //Non-linear compensation
  auto bnorm=[&](float b){
    return b*(b>0? bn2/(bn2+b):1)*100/bn2;
  };
  bfn=bnorm(bh);
  memmove(dfbfn+1,dfbfn,sizeof(dfbfn)-sizeof(dfbfn[0]));
  dfbfn[0]=bfn;
  memmove(dfdt+1,dfdt,sizeof(dfdt)-sizeof(dfdt[0]));
  dfdt[0]=dt;

//Logger
//logger::stage.omega=round(wrps);
  logger::stage.beta=satuate<int>(PRM_ReadData(7)<100? bh:bfn*100,-32768,32767);
  logger::stage.eval=satuate<int>(dcore::RunLevel*20,-128,127);

//accel mode
  int tzero,uzero=readPoint((24),0,tzero);
  ucmd=uzero;
  auto btrace=[&](){
    idfwin=PRM_ReadData1000x(12)/dtu;
    idfder=-dfder(idfwin);
    int t1=PRM_ReadData1000x(13);
    int n1=t1/dtu/2;
    float p1=dfder(n1,0);
    float pk=-p1*dfder(n1,n1);
    if(pk>0 && p1<0){
      if(pk<ipeak && dcore::Tusec>ipeakt+t1){
        ipeaks+=ipeak;
        ipeakt=dcore::Tusec;
      }
    }
    else pk=0;
    ipeak=pk;
    ipeakr=ipeaks/1000/PRM_ReadData(14);
    return idfder>0;
  };
  switch(cstate){
    case 0:{ //enter to accel. state
      cstate=1;
      ipeak=ipeaks=ipeakt=istamp=ipeakr=0;
      dfinit();
    }
    case 1:
      cstate=2;
    case 2:{
      if(revs>5 && bh<(int)PRM_ReadData(40)*wmax/10){
        dcore::shift();  //RunLevel =>4
        cstate=3;
      }
      else if(wmax<PRM_ReadData100x(43)) ucmd=0;
      break;
    }
    case 3:{
      ioride=interp<int>(0,100,PRM_ReadData100x(42),wmax);   //override
      if(btrace()){
        istamp+=dtu;
        if(istamp>interp<int>(PRM_ReadData1000x(44),0,PRM_ReadData(46),bfn)){
//          if(PRM_ReadData(6)<100) dcore::shift();  //RunLevel =>6
          ucmd=(int)ucmd*(int)ioride/100;
          cstate=99;
          istamp=dcore::Tusec;
          break;
        }
      }
      else{
        int dtn=dtu*PRM_ReadData(45)/100;
        if(istamp>dtn) istamp-=dtn;
        else istamp=0;
      }
      ucmd=(int)ucmd*(int)ioride/100;
      break;
    }
    default:{
      btrace();
      if(wrps<PRM_ReadData100x(47)){
        cstate=199;
      }
      bhzp=PRM_ReadData(8)*interp<int>(100,PRM_ReadData(15),100,ipeakr)/100;  //zero pos adaptation
      int ovr=interp<int>(100,PRM_ReadData(41),100,ipeakr);  //override adaptation
      if(ioride>ovr) ioride=ovr;
      if(ipeakr>70) dcore::shift();  //RunLevel =>6
      setPol(interp<int>(PRM_ReadData(10),PRM_ReadData(9),wmax,wrps),0);
      break;
    }
  }

//steady mode
  int uipro=readProf((24),(int)dcore::Tmsec+[&](int t){ return t>tzero? -t+tzero:0;}(istamp/1000))*ioride/100;
  int uppro=readProf((32),dcore::Tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zinitial=zinteg=ucmd;
      zfref=PRM_ReadData(50);
      zvdth=[](int n){ int d=n/10; n%=10; for(int i=0;i<n;i++) d*=10; return d;}(PRM_ReadData(60));
    }
    case 100:{
//velocity adaptation
      float kw=wrps/wmax;
//spool inertia adaptation
      float bfref=zfref*SQR(kw);
//plant output
      float bffbk=dfbfn[0];
      float vdfbk=idfder;
      if(PRM_ReadData(7)>=100) logger::stage.beta=satuate<int>(bffbk*100,-32768,32767);
//force control
      float kfp=interp<int>(PRM_ReadData(48),PRM_ReadData(49),100,ipeakr);
      float vdcmd=(bfref-bffbk)*(kw*kfp);  //Force P-control
//velocity diff control
      float vderr=vdcmd-vdfbk;
      int vdeval=dfeval(idfwin,-idfder)/zvdth;
      if(vdeval>50){   //feedback reliability too short
        ucmd=satuate<float>(zinteg,0,zinitial);
      }
      else{
        float zpcmd=satuate<float>(vderr*(kw*PRM_ReadData(56))/1000,-100,PRM_ReadData(57));  //V-diff P-control
        float zicmd=satuate<float>(vderr*(kw*PRM_ReadData(58))/10000,-100,PRM_ReadData(59));  //V-diff I-control
        zinteg=satuate<float>(zinteg+LSBSEL(PRM_ReadData(58),zinteg,zinitial)*zicmd*dt,uipro,zinitial);   //V-diff I-control
//canceller
       float zcan=satuate<float>(bh/wrps*PRM_ReadData(62),0,zinitial-zinteg);    //duty cmd by disturbance canceller
//output
        float zneg=satuate<float>(LSBSEL(PRM_ReadData(56),zinteg,zinitial)*zpcmd/100,uppro-zinteg,zinitial-zinteg);
        if(zneg>0){
          zcan+=zneg;
          zneg=0;
        }
        ucmd=satuate<float>(zinteg+zneg+zcan,0,zinitial);
      }
      switch((PRM_ReadData(7)/10)%10){
        case 2:logger::stage.eval=satuate<int>(zinteg,-128,127);break;
        case 3:logger::stage.eval=satuate<int>(vdcmd/50,-128,127);break;
        case 4:logger::stage.eval=satuate<int>(vdfbk/50,-128,127);break;
        case 5:logger::stage.eval=satuate<int>(vderr/50,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(ipeakr,-128,127);break;
        case 7:logger::stage.eval=satuate<int>(vdeval,-128,127);break;
        case 8:logger::stage.eval=satuate<int>(bhzp,-128,127);break;
      }
      break;
    }
    case 199:
      cstate=200;
      zinitial=zinteg;
    case 200:
      ucmd=zinitial;
      break;
  }
  if((PRM_ReadData(7)/10)%10==0){
    switch(PRM_ReadData(7)%10){
      case 1: logger::stage.eval=satuate<int>((cstate%100)*20,-128,127); break;
      case 2:logger::stage.eval=satuate<int>((micros()-tstamp)/10,-128,127);break;
      case 3: logger::stage.eval=satuate<int>(ucmd,-128,127); break;
    }
  }
  return ucmd; 
}

} //end of namespace
