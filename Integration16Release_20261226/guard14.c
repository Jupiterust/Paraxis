/* I14 offline observation only. Board order F1,F2,F3,R1,R2,R3.
 * Each row represents a full, fresh snapshot, not a delta.
 * Evidence values 1 confirmed, 0 false, 2 unknown. Invalid also vetoes.
 * No gate, torque, I/O, acknowledgement, enable or re-arm outputs. */
#include <stdint.h>
#if defined(_WIN32)
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
/* Health: localA,witnessA,localB,witnessB,timestamp,rail,map,stopLoop.
 * Hip also needs EF_high, remote continuity, independent EF test, EF freshness.
 * Transport failure: caller MUST mark affected evidence unknown on each deadline.
 * Witnesses: same event + timing qualified, gate A/B quiet, source forward/reverse quiet,
 * local CORE forward/reverse quiet, phase A/B quiet, net torque A/B gone, external support.
 * All lower observations are instantaneous; latched evidence cannot prove current isolation.
 */
EXPORT uint32_t observe14(uint32_t n,const uint8_t *input,uint32_t *y){
 if(!n || n>65536 || !input || !y) return 64;
 uint32_t lock=0, seen=0, lost=0;
 for(uint32_t t=0;t<n;t++){
  uint32_t bad=0,quiet=0,zero=0,support=0;
  for(uint32_t b=0;b<6;b++){
   const uint8_t *p=input+((t*6+b)*24);
   uint32_t bit=1u<<b;
   for(uint32_t j=0;j<((b==3||b==5)?8u:12u);j++)
    if(p[j]!=1)bad|=bit;
   lock|=bad;
   if(!(lock&bit)||p[12]!=1) continue;
   uint32_t q=bit;
   for(uint32_t j=13;j<=20;j++) if(p[j]!=1)q=0;
   quiet|=q;
   if(p[21]==1)zero|=1u<<(2*b);
   if(p[22]==1)zero|=2u<<(2*b);
   if(p[23]==1)support|=bit;
  }
  lost|=seen&~quiet;
  seen|=quiet;
  uint32_t *z=y+t*8;
  z[0]=bad;z[1]=lock;z[2]=quiet;z[3]=zero;z[4]=support;z[5]=lost;
  z[6]=0;z[7]=0;
 }
 return lock;
}
