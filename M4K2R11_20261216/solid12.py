"""Build solid backup plate comparator with identical K12R axial tie subassembly."""
from merge12 import *
import merge12,kscan12
from pathlib import Path
def localS():
 a=old()
 plate=get('K12S_local.step')[15]
 for j in '1234':a['F'+j+'_0']=plate
 return a
old=merge12.local6
if __name__=='__main__':
 merge12.local6=localS
 f=get('K12S_local.step')
 for x,y in zip(f[:15],get('K12R_local.step')[:15],strict=True):
  print(vol(x),vol(y),vol(x)+vol(y)-2*common6(x,y),flush=True)
  assert abs(vol(x)-vol(y))<1e-7 and max(abs(a-b)for a,b in zip(g.box(x),g.box(y)))<1e-7
 # See standalone solidbuild12.py for STEP generation
 import solidbuild12
 a=merge12.view6()
 for n in '1234':a['M'+n+'_2']=g.compound(f[:14])
 kscan12.check4(kscan12.pack(a),'K12S')

