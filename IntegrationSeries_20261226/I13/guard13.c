/* Offline observer only, no GPIO, enable or reset entry.
   Six local sticky latches and a separate observer for collective inhibit.
   Electrical channels are abstract evidence, not computed from CAN. */
#include <stdint.h>
#include <stdatomic.h>
typedef struct { atomic_uint latch; } Guard13;
enum { EF_READ=1, EF_DIAG=2, EF_TIME=4, POWER=8, PAIR=16, CORE=32,
       CURRENT=64, TOPOLOGY=128, OTHER=256 };
static unsigned inspect(unsigned hip,unsigned bits,unsigned known) {
    unsigned bad=0;
    /* Each bit is a required healthy observation. Unknown always vetoes. */
    unsigned missing=~(bits & known);
    if ((bits|known)>4095) bad|=OTHER;
    if(missing & 1) bad|=POWER;
    if(missing & 2) bad|=PAIR;
    if(missing & 4) bad|=TOPOLOGY;
    if(missing & 8) bad|=CURRENT;
    if(missing & 16) bad|=OTHER; /* independent stop loop */
    if(hip){
        if(missing & 32) bad|=EF_READ;
        if(missing & (64|128)) bad|=EF_DIAG; /* continuity, independence */
        if(missing & 256) bad|=EF_TIME;
    }else{
        if(missing & (512|1024|2048)) bad|=CORE; /* ankle status, drive veto path, freshness */
    }
    return bad;
}
static unsigned veto(Guard13 *g,unsigned id,unsigned bits,unsigned known) {
    unsigned code=id>=6 ? OTHER:inspect(id!=3 && id!=5,bits,known);
    unsigned trip=code? (id>=6?63u:1u<<id):0;
    atomic_fetch_or_explicit(&g->latch,trip,memory_order_seq_cst);
    return code;
}
static unsigned mask(Guard13 *g){return atomic_load_explicit(&g->latch,memory_order_seq_cst);}
__declspec(dllexport) unsigned probe13(unsigned id,unsigned bits,unsigned known,unsigned *out) {
    Guard13 g={0};
    unsigned a=veto(&g,id,bits,known);
    out[0]=mask(&g);
    for(unsigned i=0;i<6;i++) veto(&g,i,4095,4095);
    out[1]=mask(&g);
    return a;
}
__declspec(dllexport) unsigned run13(unsigned n,const unsigned *e,unsigned *out) {
    Guard13 g={0};
    if(!n||n>256||!e||!out)return 64;
    for(unsigned i=0;i<n;i++) {
        unsigned code=veto(&g,e[3*i],e[3*i+1],e[3*i+2]);
        out[i*2]=code;out[i*2+1]=mask(&g);
    }
    return mask(&g);
}

