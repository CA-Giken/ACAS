#include "Logger.h"
#ifdef ARDUINO
#include "Arduino.h"
#else
#include <string.h>
#include <math.h>
#include <stdio.h>
uint32_t micros(){
  auto alog=logger::trace(logger::length-1);
  return alog->stamp;
}
#endif

#ifndef NULL
#define NULL 0
#endif
#ifndef INT16_MIN
#define INT16_MIN -32768
#endif
#ifndef INT16_MAX
#define INT16_MAX 32767
#endif


#define BUFMIN 200   //minimum window size

namespace logger{
#ifdef TARGET_NRF52840
  static struct ALOG buf[1440];
  void ALOG::print(){
#ifdef ARDUINO
    Serial.print(stamp); Serial.print(" ");
    Serial.print(duty); Serial.print(" ");
    Serial.print(beta); Serial.print(" ");
    Serial.print(eval); Serial.print(" ");
    Serial.print(interval); Serial.print(" ");
    Serial.print(mode); Serial.print(" ");
    Serial.print(latency); Serial.print(" ");
    Serial.print(omega); Serial.print(" ");
    Serial.println(cmd);
#endif
  }
#endif
#ifdef _RENESAS_RA_
#define RINGBUF
  static struct ALOG buf[BUFMIN];
  void ALOG::print(){
#ifdef ARDUINO
    Serial.print(stamp); Serial.print(" ");
    Serial.print(duty); Serial.print(" ");
    Serial.print(beta); Serial.print(" ");
    Serial.println(eval);
#endif
  }
#endif
  static struct ALOG *data=buf;
  struct ALOG stage;
  static int32_t tzero;
  int16_t length;
  static int16_t nsweep,zmark;
  void clear(){
    memset(&stage,0,sizeof(stage));
    stage.stamp=0xFFFFFFFF;
  }
  inline int limit(){
    return sizeof(buf)/sizeof(buf[0]);
  }
  int mark(){ return zmark=length; }
  void start(){
    clear();
    tzero=micros();
    length=nsweep=zmark=0;
  }
  void latch(){
    if(stage.stamp==0xFFFFFFFF) stage.stamp=micros()-tzero;
    buf[length%limit()]=stage;
    length++;
    stage.stamp=0xFFFFFFFF;
  }
  ALOG *trace2(int index){
    if(index<zmark) return NULL;
    else return trace(index);
  }
  ALOG *trace(int index){
    if(index>=length) return NULL;
    else if(index>(int)length-limit()) return buf+(index%limit());
    else return NULL;
  }
  float N2(int n1,int k){
    int16_t cval[BUFMIN];
    int nsamp=length-n1;
    if(nsamp>BUFMIN) nsamp=BUFMIN;
    for(int i=0;i<nsamp;i++) cval[i]=logger::trace(n1+i)->beta;   //fill cval with logged data
    int s0=nintens<int16_t>(cval,nsamp,k);
    if(k==1) return s0;
    int h=k-1;
    int s1=nintens<int16_t>(cval,nsamp*h/k,h);
    int s2=nintens<int16_t>(cval+nsamp/k,nsamp*h/k,h);
    return cbrt(s0*s1*s2);
  }
/*
  float N2(int n1,int k){
    int16_t cval[BUFMIN];
    int nsamp=length-n1;
    if(nsamp>BUFMIN) nsamp=BUFMIN;
    for(int i=0;i<nsamp;i++) cval[i]=logger::trace(n1+i)->beta;   //fill cval with logged data
    float coef[4];
    int dim=3;
    int nofs=approx<int16_t>(dim,cval,nsamp,coef);  //fit to the 2nd order polynominal 
    auto neq=[&](float x){
      float y=0;
      x=(x-nofs)/nofs;
      for(int i=dim-1;i>=0;i--) y=y*x+coef[i];
      return y;
    };
    for(int i=0;i<nsamp;i++){  //cut lower factor
      int cc=neq(i);
      int cv=cval[i];
      cval[i]=cv-cc;
    }
    int dim=4;
    int nofs=approx<int16_t>(dim,cval,nsamp,coef);
    auto neq=[&](float x){
      float y=0;
      x=(x-nofs)/nofs;
      for(int i=dim-1;i>=0;i--) y=y*x+coef[i];
      return y;
    };
    float c=coef[1];
    float b=coef[2]*2;
    float a=coef[3]*3;
    float D=b*b-4*a*c;
    if(D<=0) return 0;
    D=sqrt(D);
    float x1=(-b-D)/2/a;
    if(fabs(x1)>nofs) return 0;//k*=fabs(x1)/nofs;
    float x2=(-b+D)/2/a;
    if(fabs(x2)>nofs) return 0;//k*=fabs(x2)/nofs;
    float att=1;
    if(k>0){
      for(int i=0;i<nsamp;i++){
        int cc=neq(i);
        int cv=cval[i];
        cval[i]=cv-cc;
      }
      att=exp(-variation<int16_t>(cval,nsamp)/100/k);
    }
    return fabs(neq(x1)-neq(x2))*att;
  }
  template <typename buffer_t> float variation(buffer_t *dat,int samp){
    float sig=0;
    for(int i=0;i<samp;i++){
      int d=dat[i];
      sig+=d*d;
    }
    return sqrt(sig/samp);
  }
*/
  float analyze(int samp,int k){
    if(samp<1000){   //"samp" defined as data count, else as interval in micro second
      int n=length-zmark>samp? length-samp: length-zmark;
      return N2(n,k);
    }
    int n1=length-1;
    logger::ALOG *p=logger::trace(n1);
    int ts2=p->stamp;
    for(;;n1--){
      p=logger::trace2(n1);  //trace down to zmark at most
      if(p==NULL){
        n1++;
        break;
      }
      if(ts2 - p->stamp > samp){
        break;
      }
    }
    return N2(n1,k);
  }
  void sweep(){
#ifdef ARDUINO
    if(nsweep>=length) return;
    ALOG *p=trace(nsweep++);
    Serial.print("$$ ");
    Serial.print(nsweep);
    if(p!=NULL){
      Serial.print(" ");
      p->print();
    }
    else Serial.println();
#endif
  }
}
