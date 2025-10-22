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
  static int16_t cval[BUFMIN];
  static int16_t cvalen;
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
  ALOG *traceZ(int index){
    if(index<zmark) return NULL;
    else return trace(index);
  }
  ALOG *trace(int index){
    if(index>=length) return NULL;
    else if(index>(int)length-limit()) return buf+(index%limit());
    else return NULL;
  }
  int mean(){
    int sum=0;
    for(int i=0;i<cvalen;i++) sum+=cval[i];
    return sum/cvalen;
  }
  int spread(){
    return nmima<int16_t>(cval,cvalen);
  }
  float intensity(int k){
    return nintens<int16_t>(cval,cvalen,k);
  }
  int window(){
    return logger::trace(length-1)->stamp - logger::trace(length-cvalen)->stamp;
  }
  static void rip2cval(int n1){
    cvalen=length-n1;
    if(cvalen>BUFMIN) cvalen=BUFMIN;
    for(int i=0;i<cvalen;i++){
      cval[i]=logger::trace(n1+i)->beta;
    }
  }
  int rip(int samp){
    if(samp<1000){   //"samp" defined as data count, else as interval in micro second
      int n=length-zmark>samp? length-samp: length-zmark;
      rip2cval(n);
      return n;
    }
    int n1=length-1;
    logger::ALOG *p=logger::trace(n1);
    int ts2=p->stamp;
    for(;;n1--){
      p=logger::traceZ(n1);  //trace down to zmark at most
      if(p==NULL){
        n1++;
        break;
      }
      if(ts2 - p->stamp > samp){
        break;
      }
    }
    rip2cval(n1);
    return n1;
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
