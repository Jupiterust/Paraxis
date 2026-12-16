from src import *
import beam as b
s=[];ctrl=[]
assert len(b.a)==6600
for name,r,l,h,dy,kw in [('ref',6.25,.25,.025,0,2e4),('offset',7,.24,.0225,.03,2e4),('hard',6.25,.25,.025,0,1e5)]:
 for dual in [False,True]:
  for sign in [1,-1]:
   for j,(bp,shear)in enumerate([(0,False),(2.582,False),(2.582,True),(4.5,True)]):
    b.ax=b.skew=0
    u=b.run(sign,kw,r,l,h,kw,5*kw,2e4,dy,bp,dual,shear)
    assert max(u['err'])<1e-6
    B=bp or 2.582
    f,g=[np.c_[u['X'+i],u['Y'+i]] for i in '12']
    norm=lambda x:np.linalg.norm(x,axis=1)
    v=np.maximum(norm(f),norm(g));t=abs(u['pinT'])
    c=(f+g)*.5;d=r*(f-g)/(2*B)
    core=np.maximum(norm(c+d),norm(c-d))
    dog=np.maximum(abs(u['dog']),abs(u['dog2']))
    flex=np.maximum(np.hypot(u['w1'],u['t1']),np.hypot(u['w2'],u['t2']))
    for group in ['foot','challenge']:
     G=np.array([(x['group']==group and (not dual or float(x['side'])==1)) for x in b.a])
     p=dict(name=name,dual=int(dual),sign=sign,b=bp,shear=int(shear),group=group,n=sum(G),nT=sum(G&(t>1e-5)),r=r,kw=kw,l=l,h=h,dy=dy)
     for kind,val in dict(wall=v,bend=v*(r-B)*32/(27*pi),press=core/(6*(5.16-B)),torque=t,dogMax=dog,flex=flex,err=u['err']).items():
      i=np.argmax(np.where(G,val,-1));p[kind]=val[i]
      if kind in ['wall','press','torque']:
       ctrl.append(dict(**{k:p[k]for k in ('name','dual','sign','b','shear','group','r','kw','l','h','dy')},kind=kind,value=val[i],i=i,ID=b.a[i]['i'],end=b.a[i]['end'],V=b.V[i],M=b.M[i],T=b.T[i],N=b.N[i],side=b.s[i],lead=b.b[i],k=b.k[i],gap=b.g[i],**{k:z[i]for k,z in u.items() if k not in p}))
     print(name,dual,sign,j,group,p['n'],*[round(float(p[k]),4)for k in ('wall','bend','press','torque','dogMax','flex')],flush=True)
     s.append(p)
     save('pin9',s);save('pinWitness9',ctrl)

