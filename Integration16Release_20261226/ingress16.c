/* Host-side SIL only. Replay captured frames independent of the tick16 loopback.
 * The caller supplies the trusted expected time slot and profile, not the wire.
 * Code and process isolation from the generation path. */
#include "i16.c"
typedef struct {U window,run,key,n,quant,seen,fault,committed,last;} Rx;
static U latch(Rx *r,U fault){if(!r->fault)r->fault=fault;r->seen=0;return 0;}
API U start_rx(Rx *r,U run,U key,U n,U quant){
 if(!run||run<=r->run||!key||n<8||n>UINT32_MAX-7||(quant!=1&&quant!=10)||
   (r->run&&r->window<r->n&&!r->fault))return latch(r,1);
 wipe(r,sizeof(*r));r->run=run;r->key=key;r->n=n;r->quant=quant;return 1;
}
/* hdr = {bus,standard_id,FD_BRS_flag,dlc,bytes,arrival_100ns}. */
API U ingest(Rx *r,const U *hdr,const B *p){
 if(!r->run||r->fault||r->window>=r->n)return latch(r,2);
 U l=hdr[0],id=hdr[1],len=hdr[4],stamp=hdr[5],i=r->window;
 if(l>1||hdr[2]!=1||!stamp||id>0x7ff)return latch(r,3);
 U offset=id-l*16,bit;
 if(offset==0x100){
  if(len!=32||hdr[3]!=13||stamp>3850)return latch(r,4);
  Board a={0};a.run=r->run;a.key=r->key;a.next=i;a.to[i%7]=i;
  if(!accept(&a,p,id,l,i,i>=r->n-7,r->quant))return latch(r,5);
  bit=1u<<l;
 }else{
  U frame=offset&0xf00;
  if((frame!=0x300&&frame!=0x400)||offset-frame<1||offset-frame>3)return latch(r,6);
  U ack=frame==0x400,board=l*3+offset-frame-1;
  if((ack&&(len!=12||hdr[3]!=9||stamp<5450||stamp>9800))||
     (!ack&&(len!=24||hdr[3]!=12||stamp>7500)))return latch(r,7);
  Board a={0};a.run=r->run;
  if(!witness(p,len,id,&a,i,board))return latch(r,8);
  bit=1u<<(2+6*ack+board);
 }
 if(r->seen&bit)return latch(r,9);
 if(stamp>r->last)r->last=stamp;r->seen|=bit;return 1;
}
API U commit_rx(Rx *r,U end,U health){
 if(r->fault||!r->run||r->window>=r->n||r->seen!=16383||end<r->last||end<5450||end>9800||health!=HEALTH)return latch(r,10);
 r->last=0;r->committed++;r->window++;r->seen=0;return 1;
}


