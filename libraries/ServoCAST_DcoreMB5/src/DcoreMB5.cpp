#include "Arduino.h"
#include <mbed.h>
#include <rtos.h>
#include <SetTimeout.h>
#include "Dcore.h"
#include "Logger.h"

#define LENGTH(x) (sizeof(x))/(sizeof(x[0]))

namespace pwm{//methods for gate on(turn pwm pulse high)
  static uint8_t pdiv=1;
  static uint8_t DO;//digital out pin
  const uint16_t Npwm[]={1000000/860,1000000/906,1000000/967,1000000/1019,1000000/1088,1000000/1146,1000000/1208,1000000/1290};  //PWM note table
  static uint16_t Tpwm;
  static uint8_t Ipwm;
  static uint8_t Duty; //duty command
  static mbed::PwmOut *fet;
  void config(int po,int div,int note){
    DO=po;
    pdiv=div;
    Ipwm= note<1? 1: note>LENGTH(Npwm)-2? LENGTH(Npwm)-2:note;
//    fet=new mbed::PwmOut(digitalPinToPinName(DO));
//    fet->period_us(Tpwm=Npwm[Ipwm]);
  }
  void reload(int tp,int duty){
    int tw=Npwm[Ipwm];
    int tf=tp/pdiv>>1;
    int dw=tw-tf;
    if(dw>0){
      if(dw<200) tw=Npwm[Ipwm-1];
    }
    else{
      if(dw>-200) tw=Npwm[Ipwm+1];
    }
//    if(Tpwm!=tw) fet->period_us(Tpwm=tw);
//    fet->write((Duty=duty)*(1.0/256));
    analogWrite(DO,Duty=duty);
  }
  void start(){
//    fet->write(Duty*(1.0/256));
    analogWrite(DO,Duty);
  }
  void stop(){
//    fet->write(Duty=0);
    analogWrite(DO,Duty=0);
  }
  void init(){
    stop();
  }
}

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
  static volatile int32_t Tstop;
  static volatile uint32_t dtsum,dt_1;
  static uint8_t ndiv,cdiv,Nint,istat;
  static mbed::InterruptIn* irq;
  static uint8_t DI;
//methods for sensing(pin interrupt)
  static void intr();
  static void start(int delay =0);
  static void stop();
  static void task();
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
  void start(int delay){
    if(istat!=0) return;
    if(delay) while((long)micros()-(long)Tstop<20);
    irq->rise(mbed::callback((voidFuncPtrParam)intr, (void *)NULL));
    istat=2;  //Pin intr enabled
  }
  int accel(int t_1,int t0){ //as usec
    int a=(t_1-t0)*20000/t_1;
    a=a*10000/t0;
    return a*10000/(t_1+t0);
  }
  void intr(){
    stop();
    long tnow=micros();
    long dt=tnow-Tstop;
    Tstop=tnow;
    switch(RunLevel){
    case 0:{
      RunLevel=1;
      dtsum=0;
      start(1);
      break;
    }
    case 1:
      dtsum=dt_1=dt;
      if(dt*ndiv<20000){
        RunLevel=2;
        if(ndiv>1) cdiv=ndiv-2;
        else dtsum=cdiv=0;
        sema.release();
      }
      else RunLevel=0;
      start(1);
      break;
    case 2:
    case 3:
    case 4:
    case 5:
      Accel=accel(dt_1,dt)/ndiv;
      switch(cdiv){
      case 3:
      case 2:
      case 1:
        dtsum+=dt;
        cdiv--;
        break;
      case 0:
        Interval=dtsum+dt;
        dtsum=0;
        cdiv=ndiv-1;
        sema.release();
        break;
      }
      start(1);
      break;
    }
    dt_1=dt;
  }
  void task(){
  WAIT:
    sema.acquire();
    switch(RunLevel){
    case 2:   //start callback
      RunLevel=3;
      Serial.println("RunLevel 2");
      wdt=setTimeout.set([](){
        Serial.println("sens wdt:RunLevel 2=>0");
        init();
      },20);
      (*start_callback)();
      logger::start();
      break;
    case 3:   //cont callback(acceleration)
      Tmsec=(Tusec+=Interval)>>10;
      log_pre();
      (*cont_callback)(Interval,0);
      log_post();
      logger::latch();
      setTimeout.clear(wdt);
      wdt=setTimeout.set([](){
        Serial.println("sens wdt:RunLevel 3=>0");
        (*end_callback)();
        init();
      },20);
      break;
    case 4:
      RunLevel=5;
      pwm::start();
    case 5:   //cont callback(steady)
      Tmsec=(Tusec+=Interval)>>10;
      log_pre();
      pwm::reload(Interval,(*cont_callback)(Interval,pwm::Duty));
      log_post();
      logger::latch();
      if(wdt!=0) setTimeout.clear(wdt);
      wdt=setTimeout.set([](){
        pwm::reload(3000,170);
        setTimeout.set(init,1000);  //msec
        RunLevel=0;
        Serial.println("sens wdt:RunLevel 5=>0");
        (*end_callback)();
      },20);
      break;
    }
    goto WAIT;
  }
  void init(){
    pwm::init();
    wdt=dt_1=dtsum=Interval=Tmsec=Tusec=RunLevel=0;
    start();
  }
  void shift(){
    switch(RunLevel){
      case 3: RunLevel=4; break;
    }
  }
  void config(int pi,int po,int div,int note,int){
    DI=pi;
    pwm::config(po,ndiv=div,note);
  }
  void run(StartCB_t cb_start,ContCB_t cb_cont,EndCB_t cb_end){
    start_callback=cb_start;
    cont_callback=cb_cont;
    end_callback=cb_end;
    Nint=digitalPinToInterrupt(DI);
    irq=new mbed::InterruptIn(digitalPinToPinName(Nint));
    istat=0;
    thread.start(mbed::callback(task));
    pwm::stop();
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
  void spin(){
    if(setTimeout.spinOnce()==NULL){
      NRF_WDT->RR[0]=WDT_RR_RR_Reload;
      if(millis()>100 && RunLevel==0){
        sleep(10);
      }
    }
  }
}

void log_pre(){
  log_lat=micros();
  logger::stage.stamp=dcore::Tusec;
  logger::stage.interval=dcore::Interval;
  logger::stage.mode=dcore::RunLevel;
  logger::stage.duty=pwm::Duty;
}
void log_post(){
  logger::stage.cmd=pwm::Duty;
}

