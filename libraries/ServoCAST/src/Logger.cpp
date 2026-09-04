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


#define BUFMIN 100   //minimum window size

namespace logger{
#ifdef TARGET_NRF52840
  static struct ALOG buf[1440];
  void ALOG::print(){
#ifdef ARDUINO
    Serial.print(stamp); Serial.print(" "); //int32
    Serial.print(duty); Serial.print(" "); //int8
    Serial.print(beta); Serial.print(" "); //int16
    Serial.print(eval); Serial.print(" "); //int8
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
  static int16_t nsweep;
  void clear(){
    memset(&stage,0,sizeof(stage));
    stage.stamp=0xFFFFFFFF;
  }
  inline int limit(){
    return sizeof(buf)/sizeof(buf[0]);
  }
  void start(){
    clear();
    tzero=micros();
    length=nsweep=0;
  }
  void latch(){
    if(stage.stamp==0xFFFFFFFF) stage.stamp=micros()-tzero;
    buf[length%limit()]=stage;
    length++;
    stage.stamp=0xFFFFFFFF;
  }
  ALOG *trace(int index){
    if(index>=length) return NULL;
    else if(index>(int)length-limit()) return buf+(index%limit());
    else return NULL;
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
