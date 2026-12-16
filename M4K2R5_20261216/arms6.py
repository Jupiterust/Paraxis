from core6 import *
from arms.belt4 import sleeve
def make(a,key):
 j=key[1];i=int(key[2]);z=62 if j=='C' else 69;sign=1 if j=='C' else -1
 V=I6@frameM(ref,'L',j,i)@flat(j)
 T=np.linalg.inv(flat(j))@seat(j,i)
 b=g.tx(a[key],np.linalg.inv(V))
 # Upper cap outside flange contact, head spotfaces radius 4.25.
 points=[(13,.18,20),(14.5,1.0,20),(16,2.15,20),(17.5,2.85,20),(18.5,3.,20),(21,3.,20),(24,2.9,20)]
 if j=='D':points=[(x,y*.70,w-2) for x,y,w in points]
 u=sleeve([(x,*sorted((z-.15*sign,z+h*sign)),w)for x,h,w in points])
 # keep within original disc until the rib reaches existing width
 for p in boltgroup():
  if (T@np.r_[p,1])[0]>8:u=g.cut(u,g.tx(bolt(4.25,p,6.4,11),T))
 v=g.union(b,u);assert valid(v)[:2]==(1,True),(key,valid(v))
 k=g.tx(v,V)
 return k
if __name__=='__main__':
 a=stack6();q={};rows=[]
 for j in 'CD':
  for i in (2,3):
   key='B'+j+str(i);v=make(a,key);n=str(mnum(j,i))
   near=min(g.dist(v,a['S'+n+str(o)]) for o in range(6))
   holes=[common6(v,a['S'+n+str(o)])for o in range(6)]
   print(key,vol(v)-vol(a[key]),near,sum(holes),flush=True)
   rows.append(dict(id=key,old=vol(a[key]),new=vol(v),delta_g=(vol(v)-vol(a[key]))*.0027,bolt_overlap=sum(holes)))
   q[key]=v
 save6('armmass.csv',rows)
 savepart(g.compound(list(q.values())),'K06_arms.step')

