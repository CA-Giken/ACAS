#ifndef NINTENSH
#define NINTENSH

#ifdef ARDUINO
#include "Arduino.h"
#else
#include <math.h>
#include <stdio.h>
#endif

template <typename buffer_t> inline int nintens2(buffer_t *dat,int samp,int k){
  int pi=samp/(k<<1);
  int pi12=pi/2;
  int pi16=pi/6;
  int pi56=pi*5/6;
  int sum=0;
  auto msin=[&](int w){
    int w2=w%pi;
    if(w2<pi16) return 0;
    if(w2>pi56) return 0;
    return ((w/pi)&1)? -1:1;
  };
  auto mcos=[&](int w){
    return msin(w+pi12);
  };
  int re1=0,im1=0;   //Complex Fourier Integral as k=1
  for(int i=0;i<samp;i++){
    int s=msin(i);
    int c=mcos(i);
    im1+=s*dat[i];
    re1+=c*dat[i];
  }
  return sqrt(im1*im1+re1*re1)/samp;
}

template <typename buffer_t> inline float nintens(buffer_t *dat,int samp,int k){
  int pi=samp/(k<<1);
  int pi12=pi/2;
  int pi14=pi/4;
  int pi34=pi*3/4;
  auto msin=[&](int w){
    int w2=w%pi;
    int y=4*w2*(w2-pi)/pi;
    return ((w/pi)&1)? y:-y;
  };
  auto mcos=[&](int w){
    return msin(w+pi12);
  };
  int re1=0,im1=0;   //Complex Fourier Integral as k=1
  for(int i=0;i<samp;i++){
    int s=msin(i);
    int c=mcos(i);
    im1+=s*dat[i];
    re1+=c*dat[i];
//    printf("%d %d\n",s,c);
  }
  return sqrt((float)im1*im1+(float)re1*re1)/samp/pi;
}

template <typename buffer_t> inline float pintens(buffer_t *dat,int samp){
  int sum=0,max=0,argmax=0;
  for(int i=0;i<samp;i++){
    int d=dat[i];
    if(d>0){
      sum+=d;
      if(max<d){
        argmax=i;
        max=d;
      }
    }
  }
  if(sum==0) return 0;
  float disb=0;
  for(int i=0;i<samp;i++){
    float d=dat[i];
    if(d>0){
      int cls=i-argmax;
      disb+=cls*cls*d/sum;
    }
  }
  return max/sqrt(disb/samp);
}


#endif
