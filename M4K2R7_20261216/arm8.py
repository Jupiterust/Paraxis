from common8 import *
def build(a,key):
 j=key[1];i=int(key[2]);z=62 if j=='C' else 69;sign=1 if j=='C' else -1
 V=I6@frameM(ref,'L',j,i)@flat(j)
 T=np.linalg.inv(flat(j))@seat(j,i)
 b=g.tx(a[key],np.linalg.inv(V))
 points=[(10.55,1.1,30),(11.5,1.65,30),(12.6,2.4,30),(13.6,2.85,30),(14.6,3.,29),(16,3.,27),(17.5,3.,24),(18.5,3.,22),(21,3.,20),(24,2.9,20)]
 if j=='D':points=[(x,y*.70,w-2) for x,y,w in points]
 u=sleeve([(x,*sorted((z-.15*sign,z+h*sign)),w)for x,h,w in points])
 for p in boltgroup():
  if (T@np.r_[p,1])[0]>6:u=g.cut(u,g.tx(bolt(4.15,p,6.4,11),T))
 v=g.union(b,u);assert valid(v)[:2]==(1,True)
 return g.tx(v,V)
a=stack6();q={};data=[];b=base8()
for key in arms:
 v=build(a,key) if key[1]=="C" else b[key];j=key[1];i=int(key[2]);n=str(mnum(j,i))
 for t in range(6): assert common6(v,a['S'+n+str(t)])<1e-6
 print(key,vol(v),vol(b[key]),flush=True)
 data.append(dict(key=key,new=vol(v),delta_g=.0027*(vol(v)-vol(b[key]))))
 q[key]=v
save8('arm8.csv',data)
savepart(g.compound(list(q.values())),'K08_arms.step')
