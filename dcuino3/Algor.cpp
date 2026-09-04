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
float duty;           //Q.31
//digital filter
float dfbfn[80];  //Q.24
float dfdet[80];  //Q.24
float dfdt[20];  //Q.36

//accel mode
uint16_t ioride;
uint32_t istamp;
uint16_t istrev;
float idfder;      //0-10000
float icorrz;      //sum
float icorrl;      //local minimum
int32_t icorrs;     //index
int32_t icorrd;    //denominator
//PI mode
float zinteg;    //0-300
float zinitial;  //0-300
uint16_t zpprof;

/**************************************************************************/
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
    if(t2<t1) break;
    if(y2>yp) continue;
    int dt=t2-t1;
    int a=(y2-y1)*1000/MAX(10,dt);
    if(grad>a) grad=a;
    if(t2>tp) break;
  }
  return grad;
}
void setPol(int polr,int poli){
  hcoef1=2*polr;
  hcoef2=polr*polr+poli*poli;
}

void dfpush(float dt,float bf,float db){  //(Q16.20,Q16.8)
  memmove(dfdt+1,dfdt,sizeof(dfdt)-sizeof(dfdt[0]));
  dfdt[0]=dt;  //dt;
  memmove(dfbfn+1,dfbfn,sizeof(dfbfn)-sizeof(dfbfn[0]));
  dfbfn[0]=bf;
  memmove(dfdet+1,dfdet,sizeof(dfdet)-sizeof(dfdet[0]));
  dfdet[0]=db;
}
float dfder(int nwin,float *eval,int offset =0){  //Q.0()
  if(nwin<3){
    if(eval!=NULL) *eval=0;
    if(nwin==2) return (dfbfn[offset+1]-dfbfn[offset])/dfdt[offset];
    else return 0;
  }
  float zx=0,zy=0,x=0,y=0;
  float zy2=0,zxy=0,zx2=0;
  for(int i=offset,n=offset+nwin;i<n;i++){  //linear regression
    y=dfbfn[i];
    zx+=x;
    zx2+=SQR(x);
    zy+=y;
    zy2+=SQR(y);
    zxy+=x*y;
    x+=dfdt[i];
  }
  float a1=zxy*nwin-zx*zy;
  float a2=zx2*nwin-zx*zx;
  float a=a1/a2;
  if(eval==NULL) return a;
  float b=(zy-a*zx)/nwin;
//  *eval= (zy2 -a*zxy*2 -b*zy*2 +SQR(a)*zx2 +a*b*zx*2)/nwin +SQR(b);  //=sigma^2
  x=0;
  zx=0;    //as cross count
  zx2=0;   //as sigma
  for(int i=offset,n=offset+nwin;i<n;i++){
    y=a*x+b;   //Q.20 (17+34=20)+(14)<<6
    float y1=dfbfn[i]; //Q.20
    float y2=dfbfn[i+1];
    if((y1>y && y2<y)||(y1<y && y2>y)) zx=zx+1;
    zx2+=SQR(y-y1);     //Q.9  (20+20)
    x+=dfdt[i];       //Q.34 (36)>>2
  }
//  *eval=zx2/nwin;
  *eval=zx2*zx/nwin/nwin;
  return a;
}
void prepare(){
  ucmd=revs=cstate=0;
  zpprof=nextProf(24);
}
uint16_t update(int32_t dtu,int32_t dut8){
  if(dtu==0) return 0;
  int tstamp=micros();
//Measuring section
  float dt=(float)dtu/(1L<<20);  //Q.36=dtu<<16
  wrps=m_2pi/dt;                 //(18)=(28+26)/(36)=(28+26>>16)/(36>>16)
  duty=(float)dut8/256;          //Q.31
  if(revs==0){
    wmax=wh=wro=wrps;
    bh=m_2pi*(int)dcore::Accel;   //Q.13 (28)>>15
    setPol(PRM_ReadData(10),0);
    idfder=bfn=0;
    ARRINIT(dfdt,0);
    ARRINIT(dfbfn,0);
    ARRINIT(dfdet,0);
  }
  revs++;
  if(wmax<wrps) wmax=wrps;
  float bhzp=interp<int>(PRM_ReadData(8),PRM_ReadData(9),100,icorrs);   //Q.23
  float uat=duty*wrps*bhzp*m_inv8pi;   //Q.14 (31+18+23+35)
  int nloop=dtu/1000+1;
  float dtn=dt/nloop;                  //Q.36
  for(int i=1;i<=nloop;i++){
    float wip=interp<float>(wro,wrps,nloop,i);  //Q.18
    float werr=wip-wh;   //Q.22   (18|18)<<4
    float dw=werr*hcoef1+bh-uat;  //Q.13 (22+23)>>1+(13)-(14)>>1
    float db=werr*hcoef2;  //Q.8 (22+17)
    wh+=dw*dtn;    //Q.18 (13+36)
    bh+=db*dtn;    //Q.13 (8+36)
  }
  wro=wrps;

//  float bn2=PRM_ReadData100x(11);  //Q.10
  float bn2=interp<int>(PRM_ReadData100x(12),PRM_ReadData100x(13),100,(int)icorrs);
  auto bnorm=[&](float b){
    float r=1;  //Q.10
    if(b>0) r=bn2/(bn2+b);
    return b*r*100/bn2;
  };
  bfn=bnorm(bh);
  int dfwin=PRM_ReadData1000x(14)/dtu;
  dfpush(dt,bfn,idfder= revs<dfwin? 0:-dfder(dfwin,NULL));

//Logger
//logger::stage.omega=round(wrps);
  logger::stage.beta=satuate<int>(PRM_ReadData(7)<100? bh:bfn*100,-32768,32767);
  logger::stage.eval=satuate<int>(dcore::RunLevel*20,-128,127);

//accel mode
  int tzero,uzero=readPoint((24),0,tzero);
  ucmd=uzero;
  auto vtrace=[&](int nwin,int nbot){
    if(idfder>0){
      float ymin=dfbfn[0];
      for(int i=1;i<nwin;i++){
        float y1=dfbfn[i];
        if(y1>dfbfn[0]) break;
        if(ymin>y1) ymin=y1;
        float v=(dfbfn[0]-ymin)*(dfbfn[i]-ymin)*nwin/i;
        if(icorrl<v && i>nbot) icorrl=v;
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
      if(revs>5 && bh<(int)PRM_ReadData(40)*wmax/10){
        dcore::shift();  //RunLevel =>4
        istrev=revs;
        cstate=3;
      }
      else if(wmax<PRM_ReadData100x(43)) ucmd=0;
      break;
    }
    case 3:{
      ioride=interp<int>(0,100,PRM_ReadData100x(42),wmax);   //override
      if(idfder>0){
        istamp+=dtu;
        if(istamp>interp<int>(PRM_ReadData1000x(44),0,PRM_ReadData(46),bfn)){
          cstate=99;
          istamp=dcore::Tusec;
          icorrd=a10n(PRM_ReadData(18))*(int)wmax/1000;
          icorrz=icorrl=0;
          dcore::shift();
          break;
        }
      }
      else{
        int dtn=dtu*PRM_ReadData(45)/100;
        if(istamp>dtn) istamp-=dtn;
        else istamp=0;
      }
      ucmd=(int)ucmd*(int)ioride*PRM_ReadData(41)/10000;
      break;
    }
    default:{
      if(wrps<PRM_ReadData100x(63)){
        cstate=199;
      }
      int ct=PRM_ReadData1000x(16)/dtu;
      icorrs=vtrace(ct,ct*PRM_ReadData(17)/100)/icorrd;
      int ovr=interp<int>(100,PRM_ReadData(41),100,icorrs);  //override adaptation
      if(ioride>ovr) ioride=ovr;
      break;
    }
  }

//steady mode
  int tpro=(int)dcore::Tmsec+[&](int t){ return t>tzero? -t+tzero:0;}(istamp/1000);
  int uipro=readProf((24),tpro);
  int uppro=readProf(zpprof,dcore::Tmsec);
  switch(cstate){
    case 99:{   //enter to steady state(PID control)
      cstate=100;
      zinitial=zinteg=ucmd;
    }
    case 100:{
//plant output
      float bfthr=interp<float>(PRM_ReadData(50),PRM_ReadData(51),100,(int)icorrs)*wrps/1000;
      float bffbk=bfn>0 && bfn<bfthr? 0:bfn;
      float vdfbk=idfder;
      if(PRM_ReadData(7)>=100) logger::stage.beta=satuate<int>(bffbk*100,-32768,32767);
//force control
//    float kfp=PRM_ReadData(48)*interp<int>(PRM_ReadData(50),100,(int)wmax,(int)wrps)/100;
      float kfp=PRM_ReadData(48);   //Q9
      float vdcmd=kfp*satuate<float>(-bffbk,-100,PRM_ReadData(49));  //Q=vdfbk Force P-control
//velocity diff control
      float vderr=(vdcmd-vdfbk)*(int)PRM_ReadData(52)/100;//+vdeval;
      float zicmd=satuate<float>(vderr,-100,PRM_ReadData(54));
      float kvp=interp<int>(0,PRM_ReadData(56),(int)wmax,(int)wrps);
      float zpcmd=satuate<float>(kvp*vderr/100,-100,PRM_ReadData(57));
      float zgrad=-readGrad((24),tpro,(int)zinteg); //gain limit
      zinteg=satuate<float>(zinteg+zgrad*zicmd/100*dt,uppro,zinitial);
//canceller
      float zcan=satuate<float>(bh/wrps*(int)PRM_ReadData(60),0,zinitial);
      float zneg=satuate<float>(zinteg*zpcmd/100,uppro-(int)zinteg,(int)(zinitial-zinteg));
      if(zneg>0){
        zcan+=zneg;
        zneg=0;
      }
      ucmd=satuate<int>(zinteg+zneg+zcan,0,(int)zinitial);
      ucmd=ucmd*ioride/100;

      switch((PRM_ReadData(7)/10)%10){
        case 2:logger::stage.eval=satuate<int>(zinteg,-128,127);break;
        case 3:logger::stage.eval=satuate<int>(vdcmd/50,-128,127);break;
        case 4:logger::stage.eval=satuate<int>(vdfbk/50,-128,127);break;
        case 5:logger::stage.eval=satuate<int>(vderr,-128,127);break;
        case 6:logger::stage.eval=satuate<int>(icorrs,-128,127);break;
//        case 7:logger::stage.eval=satuate<int>(vdeval,-128,127);break;
//        case 8:logger::stage.eval=satuate<int>(bhzp,-128,127);break;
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
