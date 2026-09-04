#ifndef _Dcore_h
#define _Dcore_h

#include  "Arduino.h"

namespace dcore{
  typedef void (*StartCB_t)();
  typedef uint16_t (*ContCB_t)(int32_t interval_usec,int32_t duty);
  typedef void (*EndCB_t)();
  extern uint8_t RunLevel;
  extern int32_t Accel; //acceleration in rev/s**2
  extern uint32_t Interval; //interval in usec
  extern uint32_t Tusec; //elapsed time in usec
  extern uint16_t Tmsec; //elapsed time in msec
  void config(int sensPort,int gatePort,int ndiv=2,int pwmNote=1,int dutyNominal =0);
  void run(StartCB_t,ContCB_t,EndCB_t);
  void shift();  //switch to deceleration mode
  void sleep(uint16_t ms);
  void spin();
}

#endif
