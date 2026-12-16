from common4 import *
from arms.belt4 import mk4
from locks.lock4 import kit4
from fixed.fixed4 import local
import integrate
def build4():
 a=allparts();b=local();assert sha(d4/'fixed/fixed4.py')=='2B9D8D6251180611D17DDDD0270BFBF0D83E432748F6DB7FCD4DF89DE0CCF5E2'
 for j in 'CD':
  for i in (2,3):
   k=j+str(i);n=mnum(j,i)
   a['B'+k]=holes(j,i,mk4(j,i))
   a['B'+k]=g.cut(a['B'+k],g.tx(bolt(10.3,[0,0,0],-1,8),seat(j,i)))
   if j=='D':
    a['B'+k]=g.cut(a['B'+k],ax(103.4,117.4,9.25))
   for sub,v in kit4(j).items():a['H'+k+sub]=v
   a['R'+str(n)]=b['RearRing'];a['W'+str(n)]=b['WireEnvelope']
   for key,v in screws().items():a['S'+str(n)+key]=v
 return a
def transforms(t,side,a):
 T=tr(t,side,a)
 for k in a:
  if k[0] in 'RWS':T[k]=T['M'+k[1]+('_0' if k[0]=='S' else '_1')]
 return T
def world4(t,side,a):
 o,R,_=frame(t,side);U=np.linalg.inv(xf(R,o));T=transforms(t,side,a)
 return {k:g.tx(v,U@T[k]) for k,v in a.items()}
def export4(a):
 integrate.save=write4
 def writer(n,a):
  if n.endswith('_parts.csv'):
   for v in a:
    if v['key'][0]=='R':v.update(rho=2.7,grams=v['volume']*.0027)
  write4(n,a)
 integrate.save=writer
 keys=[k for k in a if k[0] not in 'MW']
 output({k:a[k] for k in keys},'K04')
 vals=readcsv('K04_compare.csv')
 assert max(abs(float(r['delta'])) for r in vals)<.01
 b=list(g.walk(g.read('K04.step'),g.TopAbs_SOLID))
 a.update(dict(zip(keys,b)))
 pairs(a)
if __name__=='__main__':
 a=build4();print(len(a),flush=True)
 export4(world4(ref,'L',a))
