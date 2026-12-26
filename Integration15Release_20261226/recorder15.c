/* Offline capture candidate, one writer. Explicit serialization in 32-bit words.
   Not interrupt-safe; persistence, energy hold-up and board integration unverified.
   All diagnostic reads require a frozen buffer. Records are not control outputs. */
#include <stdint.h>
#ifdef _WIN32
#define API15 __declspec(dllexport)
#else
#define API15
#endif
enum {DEPTH=64,WORDS=62,POST=31};
typedef uint32_t u32;
typedef struct {u32 pos,n,tripped,post,frozen,run,last,invalid;u32 d[DEPTH][WORDS];} rec15;
API15 u32 size15(void){return (u32)sizeof(rec15);}
API15 u32 append15(rec15 *r,u32 run,u32 i,u32 stamp,u32 legacy,u32 ack_to,const u32 *report,const int32_t *q){
 if(!r||r->frozen)return 2;
 if(!run||i>=60000||stamp!=i*1000u||!report||!q||report[11]>1||report[12]||report[13]||
    (r->n&&(i!=r->last+1||r->run!=run))){
  r->invalid=r->frozen=1;return 3;
 }
 r->last=i;r->run=run;
 u32 *v=r->d[r->pos];
 v[0]=run;v[1]=i;v[2]=stamp;v[3]=legacy;v[4]=ack_to;
 for(u32 j=0;j<14;j++)v[j+5]=report[j];
 for(u32 j=0;j<36;j++)v[19+j]=report[11]?(u32)q[j]:0x80000000u;
 /* 55..60 reserved for independent observations. Unknown, never inferred from zeros. */
 for(u32 j=55;j<=60;j++)v[j]=0x80000000u;
 v[61]=0x15310000u|i;
 r->pos=(r->pos+1u)%DEPTH;if(r->n<DEPTH)r->n++;
 if(r->tripped){if(++r->post==POST)r->frozen=1;}
 else if(legacy||ack_to||report[0]||report[1])r->tripped=1;
 return r->frozen;
}
API15 u32 snapshot15(rec15 *r,u32 *out,u32 capacity){
 if(!r||!out||capacity<8+DEPTH*WORDS)return 0;
 r->frozen=1;
 out[0]=r->n;out[1]=r->tripped;out[2]=r->post;out[3]=r->invalid;
 out[4]=r->run;out[5]=r->last;out[6]=0;out[7]=0;
 for(u32 i=0;i<r->n;i++)
  for(u32 j=0;j<WORDS;j++)out[8+i*WORDS+j]=r->d[(r->pos+DEPTH-r->n+i)%DEPTH][j];
 return 8+r->n*WORDS;
}

