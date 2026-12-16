from base10 import read
from src import *
import bands
s=read('beam.py')
s=s[:s.index('  a0=r-bpin;')]+'  CC=integral(r,bpin,width)\n'+s[s.index('  Winv='):]
Path('beam10.py').write_text('from bands import integral\n'+s)
import beam10 as b
s=[];ctrl=[]
for name,r,l,h,dy,kw in [('ref',6.25,.25,.025,0,2e4),('offset',7,.24,.0225,.03,2e4),('hard',6.25,.25,.025,0,1e5)]:
 for dual,sign in product((False,True),(1,-1)):
  for bp,width in [(2.582,0),(2.582,5.156),(3.25,3.82),(3.75,2.82),(4.25,1.82),(4.5,1.32)]:
   b.ax=b.skew=0;b.width=width
   u=b.run(sign,kw,r,l,h,kw,5*kw,2e4,dy,bp,dual,True)
   assert max(u['err'])<1e-6
   f,g=[np.c_[u['X'+i],u['Y'+i]]for i in '12']
   norm=lambda x:np.linalg.norm(x,axis=-1)
   v=np.maximum(norm(f),norm(g));t=abs(u['pinT'])
   c=(f+g)*.5;d=r*(f-g)/(2*bp)
   core=np.maximum(norm(c+d),norm(c-d))
   dog=np.maximum(abs(u['dog']),abs(u['dog2']))
   flex=np.maximum(np.hypot(u['w1'],u['t1']),np.hypot(u['w2'],u['t2']))
   # sampled bending plus exact interval bound from bounded second derivative
   A=bands.grid(r,bp,width)
   bend=np.hypot(A@np.stack([f[:,0],g[:,0]]),A@np.stack([f[:,1],g[:,1]])).max(0)*32/(27*pi)
   bound=bend+width*core/(8*32**2)*32/(27*pi)
   for group in ['foot','challenge']:
    G=np.array([(x['group']==group and (not dual or float(x['side'])==1)) for x in b.a])
    p=dict(name=name,dual=int(dual),sign=sign,b=bp,width=width,group=group,n=sum(G),nT=sum(G&(t>1e-5)),r=r,kw=kw,l=l,h=h,dy=dy)
    for kind,val in dict(wall=v,bend=bend,upper=bound,press=core/(3*(width or 5.156)),torque=t,dogMax=dog,flex=flex,err=u['err']).items():
     i=np.argmax(np.where(G,val,-1));p[kind]=val[i]
     if kind in ['wall','bend','press','torque']:
      ctrl.append(dict(**{k:p[k]for k in ('name','dual','sign','b','width','group','r','kw','l','h','dy')},kind=kind,value=val[i],i=i,ID=b.a[i]['i'],end=b.a[i]['end'],V=b.V[i],M=b.M[i],T=b.T[i],N=b.N[i],side=b.s[i],lead=b.b[i],k=b.k[i],gap=b.g[i],**{k:z[i]for k,z in u.items() if k not in p}))
    print(name,dual,sign,bp,width,group,p['n'],*[round(float(p[k]),4)for k in ('wall','bend','upper','press','torque','dogMax','flex')],flush=True)
    s.append(p)
    save('pin10',s);save('pinWitness10',ctrl)

