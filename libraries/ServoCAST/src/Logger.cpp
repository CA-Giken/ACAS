#include "Logger.h"
#include "Dcore.h"
#include "SetTimeout.h"
#ifdef ARDUINO
#include "Arduino.h"
#else
#include <string.h>
#include <math.h>
uint32_t micros(){
  auto alog=logger::trace(logger::length-1);
  return alog->stamp;
}
#endif

#ifndef NULL
#define NULL 0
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
  ALOG *trace(int index,int mark){
    if(index<zmark) return NULL;
    else return trace(index);
  }
  ALOG *trace(int index){
    if(index>=length) return NULL;
    else if(index>(int)length-limit()) return buf+(index%limit());
    else return NULL;
  }
  template <typename buffer_t> float variation(buffer_t *dat,int samp){
    float sig=0;
    for(int i=0;i<samp;i++){
      int d=dat[i];
      sig+=d*d;
    }
    return sqrt(sig/samp);
  }
  float N(int n1,int dim,int th){
    int16_t cval[BUFMIN];
    int nsamp=length-n1;
    if(nsamp>BUFMIN) nsamp=BUFMIN;
    for(int i=0;i<nsamp;i++) cval[i]=logger::trace(n1+i)->beta;   //fill cval with logged data
    int upth=INT16_MAX;
    int lwth=-INT16_MIN;
    if(th>0){
      qsort(cval,nsamp,sizeof(cval[0]),[](const void *a,const void *b){  //sort downward
        return *(int16_t *)b-*(int16_t *)a;
      });
      upth=cval[nsamp*th/100];
      lwth=cval[nsamp-1];    //cval[nsamp*(100-th)/100-1];
      for(int i=0;i<nsamp;i++) cval[i]=logger::trace(n1+i)->beta;  //fill cval again
    }
    double coef[POLYNOMINAL];
    int nofs=approx<int16_t>(dim,cval,nsamp,upth,lwth,coef);
    auto neq=[&](double x){
      double y=0;
      x=(x-nofs)/nofs;
      for(int i=dim-1;i>=0;i--) y=y*x+coef[i];
      return y;
    };
    for(int i=0;i<nsamp;i++){
      int cc=neq(i);
      int cv=cval[i];
      cval[i]= (cv<=upth && cv>=lwth)? cv-cc:0;
#ifdef ONE_SPAN_TEST
      printf("%lu %d %d %d %d %d %d\n",pv[i].stamp,pv[i].beta,pv[i].sigma,pv[i].duty,cv,cc,cval[i]);
#endif
    }
    float sig=variation<int16_t>(cval,nsamp);
    return sig;
  }
  float analyze(int samp,int dim,int th){
    if(samp<1000)   //"samp" defined as data count, else as interval in micro second
      return N(length-zmark>samp? length-samp: length-zmark,dim/100,th);
    int n1=length-1;
    logger::ALOG *p=logger::trace(n1);
    int ts2=p->stamp;
    for(;;n1--){
      p=logger::trace(n1,1);  //trace with zmark valid
      if(p==NULL){
        n1++;
        break;
      }
      if(ts2 - p->stamp > samp){
        logger::zmark=n1;
        break;
      }
    }
    float s0=N(n1,dim/100,th);
    int dw=dim%100;
    if(dw==0) return s0;
    float s1=N(n1,dim/100+1,th);
    return (s0*(100-dw)+s1*dw)/100;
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
