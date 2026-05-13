#include "Arduino.h"
#include <mbed.h>
#include <rtos.h>
#include <SetTimeout.h>
#include "Dcore.h"
#include "Logger.h"
#include "NRF52_MBED_TimerInterrupt.h"

static NRF52_MBED_Timer ITimer0(NRF_TIMER_3);   //PWM
static NRF52_MBED_Timer ITimer1(NRF_TIMER_4);   //Debouncer and PWM blocker

#define T_PWM_MIN 70 //usec
#define T_WAIT 200 //usec
#define T_BOUNCE 200  //usec
#define T_INTR_MIN 1000 //usec

#define LENGTH(x) (sizeof(x))/(sizeof(x[0]))

//#define DUMMYLOG
#ifdef DUMMYLOG
#include "castlog.h"
#endif

namespace dcore{//DC core
  uint8_t RunLevel;
  uint32_t Tusec;
  uint16_t Tmsec;
  uint32_t Interval;
  int32_t Accel;  //rev/s**2
  static StartCB_t start_callback;
  static ContCB_t cont_callback;
  static EndCB_t end_callback;
  static void init();

  static rtos::Thread thread(osPriorityHigh);  //rotation sensor
  static rtos::Semaphore sema;
  static long wdt;
  static volatile int32_t Tm;
  static volatile uint32_t dtsum,dt_1;
  static uint8_t ndiv,cdiv,Nint,istat;
  static mbed::InterruptIn* irq;
  static uint8_t DI;
  static uint16_t debounce=0;
//methods for sensing(pin interrupt)
  static void intr();
  static void start(int);
  static void stop();
  static void task();
}

namespace pwm{//methods for gate on(turn pwm pulse high)
  static uint8_t pdiv=1;
  static uint8_t DO;//digital out pin
  static uint16_t Count; //Switch count
  static uint16_t Interval; //Switch interval
  static uint16_t Treq; //Turn on time cmd
  static uint16_t Tact; //actual turn on time sum
  static uint16_t Ton; //latch for Tact
  static uint16_t Tirqe; //IRQ enable delay after intr_off
//	698Hz/F5 784Hz/G5 880Hz/A5 988/B5 1046Hz/C6	1175Hz/D6
//  const uint16_t Tpwm0=1000000/880;  //primary period
//  const uint16_t TpwmS=1000000/1046; //shorter period
//  const uint16_t TpwmL=1000000/784;  //longer priod
  const uint16_t Tpwm[]={1000000/860,1000000/906,1000000/967,1000000/1019,1000000/1088,1000000/1146,1000000/1208,1000000/1290};
  const auto Npwm=sizeof(Tpwm)/sizeof(Tpwm[0]);
  static uint8_t Ipwm;
  static uint8_t Duty; //duty command
  static bool Block;
  void on(); //to turn gate on
  void off(); //to turn gate off
  static void intr_on(); //interrupt callback to turn pulse high
  static void intr_off(); //interrupt callback to turn pulse low
  void stop(); //stop pwm sequence
  void start();
  void start1(uint32_t t_rev);
  void startN(uint32_t t_rev);
}

namespace pwm{//methods for pwm
  void init(){
    off();
    Ton=Tact=Treq=Count=Interval=Duty=0;
    Block=true;
  }
  void on(){ digitalWrite(DO,HIGH);}
  void off(){ digitalWrite(DO,LOW);}
  static void intr_off(){
    off();
    ITimer1.setFrequency(1,[](){});
    Tact+=Treq;
    if(Count==0){
      Block=true;
      Ton=Tact;
      Tact=0;
      dcore::start(0);
    }
  }
  static void intr_off2(){
    off();
    Block=true;
    Ton=Tact+=Treq;
    Tact=0;
    if(Tirqe>0) ITimer1.setInterval(Tirqe,[](){
      ITimer1.setFrequency(1,[](){});
      dcore::start(0);
    });
    else{
      ITimer1.setFrequency(1,[](){});
      dcore::start(0);
    }
  }
  static void intr_on(){
    switch(Count){
      case 0: return;
      case 101: ITimer0.setInterval(Interval,intr_on);
    }
    Count--;
    if(!Block){
      int32_t tnow=micros();
      int32_t tnex=dcore::Tm+dcore::Interval-T_WAIT;
      int32_t tnex2=dcore::Tm+dcore::Interval*13/14;
      if(tnex>tnex2) tnex=tnex2;
      Treq=(long)Interval*Duty>>8;
      tnex=tnex-tnow;
      if(Treq>tnex){
        Treq=MAX(0,tnex);
      }
      Tirqe=0;
      if(Interval>tnex){
        if(Treq>T_PWM_MIN){
          on();
          ITimer1.setInterval(Treq,intr_off2);
          tnex-=Treq;
          if(tnex>T_WAIT) Tirqe=tnex;
        }
        else{
          Block=true;
          Ton=Tact;
          Tact=0;
          if(tnex>T_WAIT){
            ITimer1.setInterval(tnex,[](){
              ITimer1.setFrequency(1,[](){});
              dcore::start(0);
            });
          }
          else dcore::start(0);
        }
      }
      else{
        if(Treq<T_PWM_MIN){
          Treq=T_PWM_MIN;
        }
        on();
        ITimer1.setInterval(Treq,intr_off);
      }
    }
  }
  void stop(){ Count=0;}
  void start(){
    ITimer0.setInterval(Interval,intr_on);
    if(Duty>0){
      on();
      Treq=(long)Interval*Duty>>8;
      if(Treq<T_PWM_MIN) Treq=T_PWM_MIN;
      ITimer1.setInterval(Treq,intr_off);
      Tirqe=0;
    }
    else Treq=0;
  }
  void start1(uint32_t trev){
    Interval=trev/pdiv;
    start();
    Count=pdiv-1;
    Block=false;
  }
  void startN(uint32_t trev){
    int tw=Tpwm[Ipwm];
    int tf=trev/(pdiv*2);
    int dw=tw-tf;
    if(dw>0){
      if(dw<200) tw=Tpwm[Ipwm-1];
    }
    else{
      if(dw>-200) tw=Tpwm[Ipwm+1];
    }
    
    if(Count==0){  //Start pwm
      Interval=tw;
      start();
      Count=100;
    }
    else if(Interval!=tw){  //Change frequency
      Interval=tw;
      Count=101;
    }
    else Count=99;  //Extend duration
    Block=false;
  }
  void startE(uint32_t te,int count){
    ITimer0.setFrequency(1,[](){});
    int tdly=T_BOUNCE;
    Treq=0;
    if(Duty>0){
      Treq=tdly=te*11/16;
      on();
    }
    if(count==0){
      Ton=Tact;
      Tact=0;
    }
    ITimer1.setInterval(tdly,[](){
        off();
        dcore::start(0);
        Tact+=Treq;
        ITimer1.setFrequency(1,[](){});
     });
  }
  void sweep(uint32_t duration){
    Interval=Tpwm[LENGTH(Tpwm)-1];
    Count=duration/Interval;
    ITimer0.setInterval(Interval,[](){
      if(Count==0) ITimer0.setFrequency(1,[](){});
      else on();
    });
    ITimer1.setInterval(Interval*Duty/256,[](){
      off();
      ITimer1.setInterval(Interval,[](){
        off();
        Count--;
        if(Count==0) ITimer1.setFrequency(1,[](){});
      });
    });
  }
}

//utility
static int16_t log_lat;
static void log_pre();
static void log_post();

namespace dcore{
  void stop(){
    if(istat==2) irq->rise(NULL); //Pin disabled
    istat=0;
  }
  void start(int delay){ //delay in usec
    if(istat!=0) return;
    if(delay==0){
      irq->rise(mbed::callback((voidFuncPtrParam)intr, (void *)NULL));
      istat=2;  //Pin intr enabled
    }
    else{
      istat=1;  //Pin intr enable queued
      ITimer0.setInterval(delay,[](){
        if(istat==1){
          irq->rise(mbed::callback((voidFuncPtrParam)intr, (void *)NULL));
          istat=2;  //Pin intr enabled
        }
        ITimer0.setFrequency(1,[](){});
      });
    }
  }
  int accel(int t_1,int t0){ //as usec
    int a=(t_1-t0)*20000/t_1;
    a=a*10000/t0;
    return a*10000/(t_1+t0);
  }
  void intr(){
    stop();
    long tnow=micros();
    long dt=tnow-Tm;
    Tm=tnow;
    switch(RunLevel){
    case 0:{
//      start(T_BOUNCE);
      pwm::startE(dt,0);
      RunLevel=1;
      dtsum=0;
      break;
    }
    case 1:{
//      start(T_BOUNCE);
      pwm::startE(dt,0);
      dtsum=dt_1=dt;
      int tc=dt*ndiv;
      if(tc<20000){
        RunLevel=2;
        if(ndiv>1) cdiv=ndiv-2;
        else dtsum=cdiv=0;
        sema.release();
      }
      else RunLevel=0;
      break;
    }
    case 2:
      RunLevel=3;
    case 3:
    case 4:
      Accel=accel(dt_1,dt)/ndiv;
      switch(cdiv){
      case 2:
      case 1:
//        start(T_BOUNCE);
        pwm::startE(dt,cdiv);
        dtsum+=dt;
        cdiv--;
        break;
      case 0:
        Interval=dtsum+dt;
        dtsum=0;
        sema.release();
        if(RunLevel==3){
//          start(T_BOUNCE);
          pwm::startE(dt,0);
          cdiv=ndiv-1;
        }
        else{  //RunLevel==4
          RunLevel=5;
          pwm::start1(Interval);
        }
        break;
      }
      break;
    case 5:
      Interval=dt;
      pwm::start1(dt);
      sema.release();
      break;
    case 6:
      Interval=dt;
      pwm::startN(dt);
      sema.release();
      break;
    }
    dt_1=dt;
  }
  void task(){
  WAIT:
    sema.acquire();
    switch(RunLevel){
    case 2:
      Serial.print("RunLevel 2");
      wdt=setTimeout.set([](){
        Serial.println("sens wdt:RunLevel 2=>0");
        init();
      },20);
      (*start_callback)();
      logger::start();
      break;
    case 3:
#ifndef DUMMYLOG
      Tmsec=(Tusec+=Interval)/1000;
#else
      if(logger::length<400)
        Tmsec=(Tusec+=castdat[logger::length][0])/1000;
      else
        Tmsec=(Tusec+=Interval)/1000;
#endif
      log_pre();
#ifndef DUMMYLOG
      pwm::Duty=(*cont_callback)(Interval,pwm::Ton);
#else
      (*cont_callback)(castdat[logger::length][0],0);
      pwm::Duty=10;
#endif
      log_post();
      logger::latch();
      setTimeout.clear(wdt);
      wdt=setTimeout.set([](){
        Serial.println("sens wdt:RunLevel 3=>0");
        (*end_callback)();
        init();
      },20);
      break;
    case 5:
    case 6:
#ifndef DUMMYLOG
      Tmsec=(Tusec+=Interval)/1000;
#else
      if(logger::length<400)
        Tmsec=(Tusec+=castdat[logger::length][0])/1000;
      else
        Tmsec=(Tusec+=Interval)/1000;
#endif
      log_pre();
#ifndef DUMMYLOG
      pwm::Duty=(*cont_callback)(Interval,pwm::Ton);
#else
      (*cont_callback)(castdat[logger::length][0],castdat[logger::length][0]*castdat[logger::length][1]/256);
      pwm::Duty=10;
#endif
      log_post();
      logger::latch();
      if(wdt!=0) setTimeout.clear(wdt);
      wdt=setTimeout.set([](){
        pwm::Duty=170;
        pwm::sweep(1000000L);  //usec
        setTimeout.set(init,1000);  //msec
        RunLevel=0;
        Serial.println("sens wdt:RunLevel 6=>0");
        (*end_callback)();
      },20);
      break;
    }
    goto WAIT;
  }

  void init(){
    pwm::init();
    wdt=dt_1=dtsum=Interval=Tmsec=Tusec=RunLevel=0;
    ITimer0.setFrequency(1,[](){});
    ITimer1.setFrequency(1,[](){});
    start(0);
  }
  void shift(){
    switch(RunLevel){
      case 3: RunLevel=4; break;
      case 5: RunLevel=6; break;
    }
  }
  void config(int pi,int po,int div,int note){
    DI=pi;
    pwm::DO=po;
    pwm::pdiv=ndiv=div;
    pwm::Ipwm= note<1? 1: note>pwm::Npwm-2? pwm::Npwm-2:note;
  }
  void run(StartCB_t cb_start,ContCB_t cb_cont,EndCB_t cb_end){
    start_callback=cb_start;
    cont_callback=cb_cont;
    end_callback=cb_end;
    Nint=digitalPinToInterrupt(DI);
    irq=new mbed::InterruptIn(digitalPinToPinName(Nint));
    istat=0;
    thread.start(mbed::callback(task));
    pwm::off();
//    attachInterrupt(Nint, intr, RISING);
    pinMode(DI,INPUT); //disable pullup after attachInterrupt
    init();
  }
  void sleep(uint16_t ms){
    long t=millis();
    do{
      ::sleep();
      // __WFI();
    }while((long)millis()-t<ms);
  }
}

void log_pre(){
  log_lat=micros();
  logger::stage.stamp=dcore::Tusec;
  logger::stage.latency=log_lat-dcore::Tm;
  logger::stage.interval=dcore::Interval;
  logger::stage.mode=dcore::RunLevel;
  logger::stage.duty=((uint32_t)pwm::Ton<<8)/dcore::Interval;
}
void log_post(){
  logger::stage.cmd=pwm::Duty;
}
