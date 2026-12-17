from end15 import *
from itertools import product
pre=[];window=[]
for side,Et in product('LR',[210000,110000,75000]):
 def state(P,**kw):return calc(side+'C',np.zeros(6),P,Et,**kw)
 for p,ld in product([2500,3000],[0.,-2.,2.]):
  init=state(p,lead=ld)
  for h in [0,.001,.002,.003,.005,.006]:
   f=state(p,lead=ld,imposed=init['delta'],settle=h)
   pre.append(dict(side=side,Et=Et,p=p,lead=ld,h=h,d0=init['delta'],ret=f['P'],phi=f['phi'],pMax=f['peak'],turn=h*720))
 for lead in [0.,-2.,2.]:
  # window on equivalent closure between actual forces for the same assembly state
  lo=state(2000,lead=lead)['delta'];hi=state(3000,lead=lead)['delta']
  for h in [2,5]:
   g=(hi-lo)*1000-h
   for step in [0,1,2]:
    reserve=g/2-.2-step/2
    window.append(dict(side=side,Et=Et,h=h,lead=lead,step=step,low=lo*1000,high=hi*1000,target=(hi+lo)*500+h/2,remaining=reserve,deltaP100=(state(2600,lead=lead)['delta']-state(2500,lead=lead)['delta'])*1000))
write('retained',pre);write('window',window)
# phase change under load from paired axial/angle envelope. Keep pin parallel to original shaft.
r=[]
for t in read('assembly.csv'):
 p=float(t['P0']);Et=int(t['Et']);side=t['key'][0]
 init=next(q for q in pre if q['side']==side and q['Et']==Et and q['p']==p and q['lead']==0 and q['h']==0)
 # axial datum movement from threading and axial strain
 r.append((side,Et,p,t))
from functools import lru_cache
@lru_cache(None)
def ref(side,Et,p):return calc(side+'C',np.zeros(6),p,Et)
out=[]
for side,e,p,t in r:
 o=ref(side,e,p)
 h=float(t['settle'])
 z=1000*(abs(float(t['zThr'])-o['zThr'])+abs(float(t['P'])-p)*1.03/(E*A(*tip))+h)
 phi=(float(t['phi'])+o['phi'])/1000+(float(t['cap'])+o['cap'])*rot14
 # keep conservatively 2.30 mm lever, triangle inequality for pre/post tilt
 D=z+2300*phi
 for deg in (0,.05):
  q=np.radians(deg)+phi
  err=np.hypot(5.,5+deg*500/360)
  left=14-(max(0.,err-9)+D)/np.cos(q)-7600*np.tan(q)-802.5*(1/np.cos(q)-1)
  out.append(dict(tag=t['tag'],key=t['key'],phase=t['phase'],Et=e,P0=p,h=h,deg=deg,z=z,phi=phi,D=D,left=left))
write('loadedFit',out)

