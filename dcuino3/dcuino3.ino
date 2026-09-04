#include <SetTimeout.h>
#include <ServoCAST.h>
#include <DcoreN52.h>
#include <BleN52.h>

//Algor.cpp
extern uint8_t param_table[];
extern uint8_t param_table_length;
namespace algor{
extern void prepare();
extern uint16_t update(int32_t time,int32_t duty);
}

void setup() {
  Serial.begin(115200);
  param::run(param_table,param_table_length);

  int di_sen=getDigitalPin(PRM_ReadData(0));
  int do_fet=getDigitalPin(PRM_ReadData(1));
  pinMode(di_sen,INPUT);  //rotation sensor
  pinMode(do_fet,OUTPUT);  //FET
  dcore::config(di_sen,do_fet,2,PRM_ReadData(6)%10,PRM_ReadData(6)/10);
  dcore::run(
    [](){//start callback
      algor::prepare();
      NRF_WDT->CONFIG=0x01;     // Configure WDT to run when CPU is asleep
      NRF_WDT->CRV=3276L*3;      // Timeout[s] = (CRV-1)/32768
      NRF_WDT->RREN=0x01;       // Enable the RR[0] reload register
      NRF_WDT->TASKS_START=1;   // Start WDT
    },
    [](int32_t dt,int32_t on_dt){//cyclic callback
      uint16_t d=algor::update(dt,on_dt);
      return d;
    },
    [](){//end callback 
      ble::logdump();
    }
  );

  ble::run(
    "arDCino",  //device name 
    "10014246-f5b0-e881-09ab-42000ba24f83",  //service uuid
    "20024246-f5b0-e881-09ab-42000ba24f83",  //request uuid
    "20054246-f5b0-e881-09ab-42000ba24f83"   //notification uuid
  );
  ble::led_pin=LEDB;
#if defined(ARDUINO_SEEED_XIAO_NRF52840) || defined(ARDUINO_SEEED_XIAO_NRF52840_SENSE)
  ble::led_invert=true;
#endif
  pinMode(LEDR,INPUT);
  pinMode(LEDG,INPUT);
  pinMode(LEDB,OUTPUT);
  digitalWrite(LEDB,LOW);
  setTimeout.set([]{
    digitalWrite(LEDB,HIGH);//Power LED Turn off
  },1000);
}

void loop() {
  dcore::spin();
}
