/* Host & emulated M7 only. Memory mailbox, no physical outputs.
   Per replay create fresh RAM. No software rearm entry point. */
#include "bridge15.c"
#include "recorder15.c"
static rec15 early15,terminal15;
uint32_t state15[8],hv15[16],out15[14],sz15,legacy15,timeout15;
int32_t q15[36];
uint8_t packet15[744],witness15[144];
double vlo15,vhi15;
_Static_assert(sizeof(rec15)==15904,"ring ABI");
API15 unsigned shadow15(void){
 uint32_t before=state15[0];
 unsigned rc=inspect15(state15,hv15,packet15,sz15,witness15,144,vlo15,vhi15,out15,q15);
 /* The local monotonic slot number is independent of the reported remote tick. */
 append15(&early15,hv15[1],before,before*1000,legacy15,timeout15,out15,q15);
 uint32_t severe=legacy15&(8|32|64|128|256|512|1024|2048);
 /* Hold a separate sliding tail until the first severe record. */
 if(!terminal15.frozen){
  append15(&terminal15,hv15[1],before,before*1000,severe,0,out15,q15);
  if(severe||out15[3])terminal15.frozen=1;
  else{terminal15.tripped=0;terminal15.post=0;}
 }
 return rc;
}
