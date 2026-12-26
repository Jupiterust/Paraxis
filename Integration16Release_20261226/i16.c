/* Offline transport, six simulated receivers. No HAL, no IO and no arm path. */
#include <stdint.h>
typedef uint32_t U;
typedef int32_t I;
typedef uint8_t B;
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
enum { DEPTH=7, LIVE_SIM=1, END_SIM=2, REVOKED=3, HEALTH=0x3ffff };
static const B ax[12]={3,0,2,1,4,5,7,6,11,10,9,8};
static const B guard[6]={0,1,3,2,5,4};
typedef struct {U run,key,next,to[7]; I pair[7][2],last[2];} Board;
typedef struct {U high,key,n,t,mode,first,why,quant; Board node[6];} Session;
typedef struct {U run,key,n,quant,synced,health,reset; I seed[12];} Boot;
typedef struct {
 U run,t,key,local,health,inject,target; I phase; U end,ready,validated; /* end in 100 ns */
 I req[12],ref[12],meas[12],q[12],v[12],tau[12];
} In;
typedef struct {
 U mode,why,applied,confirmed,queued,pending,valid,enable;
 I y[12]; B cmd[2][32],fb[6][24],ack[6][12];
} Out;
API U size16(U k){return k==0?sizeof(Session):k==1?sizeof(In):k==2?sizeof(Out):sizeof(Boot);}
static void wipe(void *p,U n){B *b=p;while(n--)*b++=0;}
static U le(const B *p){return (U)p[0]|(U)p[1]<<8|(U)p[2]<<16|(U)p[3]<<24;}
static void put(B *p,U x){for(U i=0;i<4;i++) p[i]=(B)(x>>(i*8));}
static I get16(const B *p){return (I)p[0]+256*((I)p[1]-(p[1]&128?256:0));}
static U crcbyte(U c,B x){
 c^=(U)x<<8;
 for(U k=0;k<8;k++) c=((c<<1)^((c&32768)?0x1021:0))&65535;
 return c;
}
static U sum(U id,const B *p,U n){
 U c=crcbyte(crcbyte(65535,(B)id),(B)(id>>8));
 for(U j=0;j<n-2;j++)c=crcbyte(c,p[j]);
 return c;
}
static void seal(B *p,U n,U id){U c=sum(id,p,n);p[n-2]=(B)c;p[n-1]=(B)(c>>8);}
static U ok(const B *p,U n,U id){return sum(id,p,n)==(U)p[n-2]+256u*p[n-1];}
static U reject(Session *s,U why){
 if(s->mode!=REVOKED){s->first=s->t;s->why=why;}
 s->mode=REVOKED;wipe(s->node,sizeof(s->node));return 0;
}
/* high is retained across stops. Trusted persistent restoration is external. */
API U open16(Session *s,const Boot *b){
 if(b->reset!=0x3fu || s->mode==LIVE_SIM || !b->run || b->run<=s->high || !b->key ||
    b->n<8 || b->n>UINT32_MAX-7 || (b->quant!=1 && b->quant!=10) ||
    b->synced!=63 || b->health!=HEALTH) return reject(s,1);
 for(U j=0;j<12;j++)if(b->seed[j]<-32767 || b->seed[j]>32767 || b->seed[j]%(I)b->quant)return reject(s,2);
 wipe(s,sizeof(*s));s->high=b->run;s->key=b->key;s->n=b->n;s->mode=LIVE_SIM;s->quant=b->quant;
 for(U m=0;m<6;m++){
  Board *a=s->node+m;a->run=b->run;a->key=b->key;
  for(U d=0;d<7;d++){a->to[d]=d;
   for(U j=0;j<2;j++){
    I z=b->seed[ax[2*m+j]];a->pair[d][j]=z;a->last[j]=1000*z;
   }
  }
 }
 return 1;
}
static U accept(const Board *a,const B *p,U id,U lane,U i,U tail,U quant){
 if(id!=0x100+16*lane||!ok(p,32,id)||le(p)!=a->run||le(p+4)!=i||a->next!=i||
    a->to[i%7]!=i||le(p+8)!=(tail?UINT32_MAX:i+7)||le(p+12)!=a->key||
    p[28]!=0x60+tail+(quant==10?2:0)||p[29]!=lane)return 0;
 for(U j=0;j<6;j++){I x=get16(p+16+j*2);if(x==-32768||x%(I)quant||(tail&&x))return 0;}
 return 1;
}
static U senses(const In *r,U j){
 return r->q[j]>=-131071&&r->q[j]<=131071&&r->v[j]>=-32767&&r->v[j]<=32767&&
   r->tau[j]>=-8191&&r->tau[j]<=8191&&r->ref[j]>=-8000000&&r->ref[j]<=8000000&&
   r->meas[j]>=-32767&&r->meas[j]<=32767;
}
static void pack(B *p,I q,I v,I tau){
 uint64_t bits=((U)q&262143u)|((uint64_t)((U)v&65535u)<<18)|((uint64_t)((U)tau&16383u)<<34);
 for(U k=0;k<6;k++)p[k]=(B)(bits>>(8*k));
}
static U witness(const B *p,U n,U id,const Board *a,U i,U m){
 if(!ok(p,n,id)||le(p)!=a->run||le(p+4)!=i)return 0;
 if(n==12)return p[8]==(0xC0u+(i<7?8:0)+m)&&(p[9]<=5||p[9]>=251);
 if(p[8]!=0x60+m||p[9]!=3)return 0;
 for(U j=0;j<2;j++){
  const B *b=p+10+6*j;
  if((le(b)&262143u)==131072u||((le(b+2)>>2)&65535u)==32768u||
      (b[4]>>2)+64u*b[5]==8192u)return 0;
 }
 return 1;
}
static void fail(Session *s,Out *o,U code){
 reject(s,code);o->mode=s->mode;o->why=s->why;o->pending=0;o->confirmed=0;
}
/* All group veto assumptions are simulated.  Post-application loss never
   rolls back the applied mask. Frames in Out are audit copies only. */
API U tick16(Session *s,const In *r,Out *o){
 wipe(o,sizeof(*o));U i=s->t,f=r->inject,b=r->target;
 if(s->mode!=LIVE_SIM){o->mode=s->mode;o->why=s->why;return 0;}
 if(r->run!=s->high||r->t!=i||r->key!=s->key||r->local!=(i?i-1:0)||
    r->health!=HEALTH||!r->validated||r->validated>4450||i>=s->n||b>=6||f>24){fail(s,o,3);return 0;}
 U tail=(i>=s->n-7),d=i%7;
 for(U j=0;j<12;j++){
  I x=r->req[j];
  if(!senses(r,j)||(!tail&&(x>32767||x< -32767||x%(I)s->quant))){fail(s,o,4);return 0;}
 }
 for(U l=0;l<2;l++){
  B *p=o->cmd[l];U id=0x100+16*l;
  put(p,s->high);put(p+4,i);put(p+8,tail?UINT32_MAX:i+7);put(p+12,s->key);
  for(U j=0;j<6;j++){U x=tail?0:(U)r->req[ax[6*l+j]];p[16+2*j]=(B)x;p[17+2*j]=(B)(x>>8);}
  p[28]=(B)(0x60+tail+(s->quant==10?2:0));p[29]=(B)l;
  if(l==b/3){
   if(f==1)put(p,s->high-1);
   if(f==2)put(p+4,i-1);
   if(f==3)put(p+8,i+6);
   if(f==4)put(p+12,s->key^1u);
   if(f==5)p[28]^=1;
   if(f==6)p[29]^=1;
   if(f==7){p[16]=0;p[17]=128;}
   if(f==21&&tail)p[16]=10;
  }
  seal(p,32,id);if(l==b/3&&f==8)p[17]^=1;
 }
 if(f==9)s->node[b].to[d]=UINT32_MAX;
 if(f==10)s->node[b].run=0;
 for(U m=0;m<6;m++){
  U l=m/3,id=0x100+16*l;
  if(!accept(s->node+m,o->cmd[l],id+(f==11&&m==b),l,i,tail,s->quant)||
     (f==12&&m==b)){fail(s,o,5);return 0;}
 }
 for(U m=0;m<6;m++){
  Board *a=s->node+m;U l=m/3,mask=1u<<guard[m];
  if(f==13 && m==b)continue; /* local missed action after preflight */
  B *p=o->fb[m],*t=o->ack[m];put(p,a->run);put(p+4,i);put(t,a->run);put(t+4,i);
  p[8]=(B)(0x60+m);p[9]=3;t[8]=(B)(0xc0+(i<7?8:0)+m);t[9]=(B)r->phase;
  for(U j=0;j<2;j++){
   U k=ax[2*m+j];pack(p+10+6*j,r->q[k],r->v[k],r->tau[k]);
   I target=a->pair[d][j]*1000+12*(r->ref[k]-250*r->meas[k]);
   I delta=target-a->last[j];a->last[j]+=delta>160000?160000:delta< -160000?-160000:delta;
   o->y[k]=a->last[j];a->pair[d][j]=get16(o->cmd[l]+16+(m%3)*4+j*2);
  }
  a->to[d]=tail?UINT32_MAX:i+7;a->next++;o->applied|=mask;
  if(!tail)o->queued|=mask;
  if(m==b){
   if(f==14)put(t,a->run-1);
   if(f==15)put(t+4,i-1);
   if(f==16)t[8]&=127;
   if(f==17)put(p,a->run-1);
   if(f==18)p[8]^=1;
   if(f==19)p[9]=2;
  }
  seal(p,24,0x301+l*16+m%3);seal(t,12,0x401+l*16+m%3);
  if(f==20&&m==b)t[10]^=1;
  if(f==22&&m==b)wipe(t,12);
  if(f==23&&m==b)wipe(p,24);
  if(f==24&&m==b){t[8]^=1;seal(t,12,0x401+l*16+m%3);}
 }
 U seen=0;
 for(U m=0;m<6;m++){
  U off=16*(m/3)+m%3;Board *a=s->node+m;
  if(witness(o->fb[m],24,0x301+off,a,i,m)&&witness(o->ack[m],12,0x401+off,a,i,m))
   seen|=1u<<guard[m];
 }
 if(seen!=63||r->phase< -5||r->phase>5||r->end>9800||r->end<5450||!r->ready||r->ready>7500||r->end<r->ready+2060){fail(s,o,6);return 0;}
 s->t++;o->confirmed=seen;
 for(U m=0;m<6;m++)for(U j=0;j<7;j++)o->pending+=s->node[m].to[j]!=UINT32_MAX;
 if(s->t==s->n){
  if(o->pending){fail(s,o,7);return 0;}
  wipe(s->node,sizeof(s->node));s->mode=END_SIM;
 }
 o->mode=s->mode;return 1;
}
API U run16(Session *s,const In *v,Out *out,U n){
 for(U i=0;i<n;i++)if(!tick16(s,v+i,out+i))return i;
 return n;
}
/* R1/R3 use only the first 8 I14 health fields. Both still require independent
   channel evidence, qualified rails, mapping, stop loop and time reference. */
API U health16(const B *b,const B *q,U group){
 U high=0;
 for(U j=0;j<6;j++){
  U good=1;const B *f=b+j*24;
  for(U k=0;k<((j==3||j==5)?8u:12u);k++)if(f[k]!=1)good=0;
  if(good)high|=1u<<j;
 }
 U ready=1;
 for(U k=0;k<14;k++)if(q[k]>1)ready=0;
 for(U k=0;k<10;k++)if(q[k]!=1)ready=0;
 /* An ACK edge requires zero and isolation. Any prior latching still
    interrupts this session even when upstream has reset its own latch. */
 if(ready&&q[13]==0&&(!q[12]||(q[10]&&q[11])))high|=64;
 if(group==1)high|=128;
 for(U j=0;j<10;j++)if(q[j]==1)high|=256u<<j;
 return high;
}
#ifndef _WIN32
__attribute__((used,section(".entry16"))) const uintptr_t entry[]={
 (uintptr_t)open16,(uintptr_t)tick16,(uintptr_t)health16,(uintptr_t)size16
};
void _start(void){for(;;){}}
#endif

