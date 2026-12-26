/* Integration15 / read-only offline evaluation. No target or peripheral access.
   State starts all-zero. One call per deadline including missed deadlines.
   Output zero bits never issue a permit. All time fields except bound_us are 0.1 us. */
#include "control/adapter15.c"
#include "guard14.c"
#include "ref12/ref/electric/power10.c"
typedef uint32_t U;
enum { E_TIME=1,E_CONFIG=2,E_LINK=4,E_POWER=8,E_HEALTH=16,E_LOST=32,E_HOST=64,E_SUPPORT=128 };
/* state: expected,run,first+1,history,boards,seenQuiet,lostQuiet,firstBits
   header: tick,expectedRun,observedRun,session,evidenceTick,deadline,profileOK,
   ready,done,end,ctrl,bound_us,powerFlags,upstreamVeto,proofMask,sourceId.
   sourceId 1 synthetic fully qualified only. proofMask bits: power,contact,
   map+polarity,FX rev,clock crossstamp,independent driver evidence.
   report[0..13] current, history, first+1, transportErr, badBoard, lockedBoard,
   quiet, zeroTorquePhysical, support, lostQuiet, powerBand, parseUsable, valid,enable.
*/
EXPORT U inspect15(U *s,const U *h,const uint8_t *packet,U size,
 const uint8_t *evidence,U bytes,double lo,double hi,U *report,int32_t *axes){
 if(!s)return INPUT;
 if(!report||!axes||!h){s[3]|=INPUT;s[4]=63;return INPUT;}
 for(int j=0;j<14;j++)report[j]=0;
 for(int j=0;j<36;j++)axes[j]=0;
 U tick=h[0],bad=0,evt=0;
 if(!s[0])s[1]=h[1];
 if(tick!=s[0]||tick>=60000||tick!=h[4]||h[5]!=9800)evt|=E_TIME;
 if(!h[1]||h[1]!=s[1]||h[1]!=h[2]||h[3]!=17||h[6]!=1||h[14]!=63||h[15]!=1)evt|=E_CONFIG;
 U err=parse15(tick,s[0],packet,size,h[7],h[8],h[9],h[10],h[11],&bad,axes);
 if(err)evt|=E_LINK;
 U power=power10(lo,hi,h[12]);
 if(power)evt|=E_POWER;
 if(h[13])evt|=E_HOST;
 uint8_t sample[144];U out[8];
 int absent=(!evidence||bytes!=144);
 for(int i=0;i<144;i++)sample[i]=absent?2:evidence[i];
 if(evt&(E_TIME|E_CONFIG))for(int i=0;i<144;i++)sample[i]=2;
 /* A missing local P18 witness invalidates end-to-end evidence correlation on that board. */
 for(int b=0;b<6;b++)if(bad&(1u<<b))sample[24*b+12]=2;
 observe14(1,sample,out);
 if(out[0])evt|=E_HEALTH;
 bad|=out[0];
 if(evt&(E_TIME|E_CONFIG|E_POWER|E_HOST))bad=63;
 if(evt&&!bad)bad=63;
 s[4]|=bad;
 /* Keep the earlier latch, require fresh instantaneous physical witnesses. */
 for(int b=0;b<6;b++)if(s[4]&(1u<<b))sample[24*b]=0;
 observe14(1,sample,out);
 s[6]|=s[5]&~out[2];s[5]|=out[2];
 if(s[6])evt|=E_LOST;
 if((out[4]&s[4])!=s[4])evt|=E_SUPPORT;
 if(evt&&!s[2]){s[2]=s[0]+1;s[7]=evt;}
 s[3]|=evt;
 if(s[0]<60000)s[0]++;
 U usable=!(err||(evt&(E_TIME|E_CONFIG)));
 if(!usable)for(int j=0;j<36;j++)axes[j]=0;
 U v[14]={evt,s[3],s[2],err,bad,s[4],out[2],out[3],out[4],s[6],power,usable,0,0};
 for(int j=0;j<14;j++)report[j]=v[j];
 return s[3];
}

