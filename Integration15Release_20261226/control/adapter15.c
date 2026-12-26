/* Offline only. No peripheral interfaces. Input: one tick of P18 feedback and witness frames.
   record[31] = lane 1/2, id LE16, DLC code, arrival LE16 in 0.1us, transport_ok, payload[24].
   verdict 0 = this snapshot conforms, NEVER a run permit. Caller owns session/clock/latches. */
#include <stdint.h>
#include <stddef.h>
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
enum { WIRE=1, TIME=2, DUP=4, MISSING=8, CRC=16, SEQ=32, FLAGS=64, RANGE=128,
       PHASE=256, TAG=512, PROOF=1024, BUDGET=2048, INPUT=4096 };
static unsigned word(const uint8_t*p){return p[0]+256u*p[1];}
static int sx(unsigned x,unsigned b){int s=1<<(b-1);return (int)(x^(unsigned)s)-s;}
static unsigned crc16(unsigned id,const uint8_t*p){
 uint32_t v=65535;
 for(int i=-2;i<22;i++){
  unsigned a=i<0?(i==-2?id&255:id>>8):p[i];
  v^=a<<8;
  for(int k=0;k<8;k++)v=(v<<1)^((v&32768)?0x1021:0);
 }
 return v&65535;
}
static unsigned bound(const unsigned *t,unsigned cost,unsigned tail){
 unsigned q=0;
 for(int i=0;i<6;i++){
  unsigned n=0;
  for(int k=0;k<6;k++)n+=t[k]>=t[i];
  unsigned u=t[i]+cost*n+tail;
  if(u>q)q=u;
 }
 return q;
}
EXPORT unsigned parse15(unsigned seq,unsigned expected,const uint8_t *data,unsigned bytes,
 unsigned ready,unsigned done,unsigned end,unsigned ctrl,unsigned uncertainty,
 unsigned *mask,int32_t *counts){
 static const unsigned i14[]={0,1,3,2,5,4},axis[]={3,0,2,1,4,5,7,6,11,10,9,8};
 if(!mask||!counts)return INPUT;
 *mask=0;
 unsigned stamp[12]={0},seen=0,err=0,last[2]={0},late=0;
 int32_t decoded[36]={0};for(int i=0;i<36;i++)counts[i]=0;
 if(!data||bytes%31||bytes>24*31||seq>=60000||expected!=seq){
  *mask=63;return INPUT;
 }
 for(unsigned k=0;k<bytes;k+=31){
  const uint8_t *f=data+k,*p=f+7;
  unsigned l=f[0]-1,id=word(f+1),ack=f[3]==4,t=word(f+4);
  unsigned base=(ack?0x401u:0x301u)+l*16;
  if(l>=2||id<base||id>=base+3||(!ack&&f[3]!=12)||f[6]!=1){err|=WIRE;*mask=63;continue;}
  unsigned b=3*l+id-base,i=b+ack*6,h=1u<<i,m=0;
  if(!t||t<last[l]||(!ack&&t>7500)||(ack&&(t<5450||t>9800)))m|=TIME;
  if(seen&h)m|=DUP;
  seen|=h;last[l]=stamp[i]=t;
  if(word(p)!=seq)m|=SEQ;
  if(ack){
   if(p[2]>>6!=3)m|=PROOF;
   int a=sx(p[2]&63,6);if(a>5||a< -5)m|=PHASE;
   if(p[3]!=17+b)m|=TAG;
   
  }else{
   if(word(p+2)!=(uint16_t)(seq-1))m|=SEQ;
   if(word(p+4)||word(p+6)!=16||word(p+20)!=65535)m|=FLAGS;
   if(crc16(id,p)!=word(p+22))m|=CRC;
   for(int j=0;j<2;j++){
    const uint8_t *s=p+8+6*j;unsigned a=axis[2*b+j];
    int q=sx(word(s)+((s[2]&3u)<<16),18),v=sx((word(s+2)>>2)+((s[4]&3u)<<14),16),u=sx(word(s+4)>>2,14);
    if(q==-131072||v==-32768||u==-8192)m|=RANGE;
    decoded[a]=q;decoded[a+12]=v;decoded[a+24]=u;
   }
  }
  if(m){err|=m;*mask|=1u<<i14[b];}
 }
 for(int i=0;i<12;i++)if(!(seen&(1u<<i))){err|=MISSING;*mask|=1u<<i14[i%6];}
 for(int j=6;j<12;j++)if(stamp[j]>ready)late++;
 if(uncertainty>5||!ctrl||ctrl>2180||ready>7500||done>9800||done<ready||end>9800||
    end<done+60||end<ready+ctrl+100+late*50||
    (seen==4095&&(ready<bound(stamp,210,100)||done<bound(stamp+6,50,40)))){
  err|=BUDGET;*mask=63;
 }
 if(!err)for(int i=0;i<36;i++)counts[i]=decoded[i];
 return err;
}

