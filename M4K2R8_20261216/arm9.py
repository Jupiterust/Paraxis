from core9 import *
arms=['BC2','BC3','BD2','BD3']
s0=stack6()
a=get(k8/'K08_arms.step')
q=[];stats=[]
for key,b in zip(arms,a):
 if key[1]=='D':q.append(b);continue
 i=int(key[-1])
 V=I6@frameM(ref,'L','C',i)@flat('C')
 T=np.linalg.inv(flat('C'))@seat('C',i)
 v=g.tx(s0[key],np.linalg.inv(V))
 points=[(11.5,1.65,30),(12.6,2.4,30),(13.6,2.85,30),(14.6,3.,29),(16,3.,27),(17.5,3.,24),(18.5,3.,22),(21,3.,20),(24,2.9,20)]
 m=.75/1.1;R0=1.65/(1-1/math.sqrt(1+m*m));x0=11.5-R0*m/math.sqrt(1+m*m)
 u=sleeve([(x,61.85,62+h,w) for x,h,w in points])
 c=g.cut(g.block(x0,61.85,-15,11.5-x0,1.8,30),g.cyl(R0,-16,32,x0,62+R0))
 u=g.union(c,u)
 u=g.cut(u,bolt(10.3,[0,0,0],60,67))
 for p in boltgroup():u=g.cut(u,g.tx(bolt(4.15,p,6.4,11),T))
 v=g.union(v,u)
 assert valid(v)[:2]==(1,True)
 new=g.tx(v,V)
 n=str(mnum('C',i))
 for t in range(6):assert common6(new,s0['S'+n+str(t)])<1e-6
 stats.append(dict(i=i,radius=R0,x0=x0,added_g=(vol(new)-vol(b))*.0027))
 print(stats[-1],flush=True)
 q.append(new)
out9('rib.csv',stats)
savepart(g.compound(q),'K09_arms.step')
