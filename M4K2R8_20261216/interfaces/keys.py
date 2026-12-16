from src import *
# Reuse only signed-gap Newton update from immutable previous source.
old=k8('key/key8.py')
solveText=old[old.index('def solve('):old.index('store=[];')]
Path('strip.py').write_text('import numpy as np\ndef norm(a):return np.linalg.norm(a,axis=-1)\n'+solveText,encoding='utf8')
import strip
a=rd('M4K2R2_20261216/flange.csv');b=rd('M4K2R4_20261216/loads5.csv')
assert len(a)==len(b)==1408
assert all(all(x[k]==y[k] for k in ('i','j','share','m')) for x,y in zip(a,b))
R=17.62;w=3.48;depth=2.4;K=8e4*w/3.6
T=np.c_[np.sin(np.radians([90,210,330])),-np.cos(np.radians([90,210,330]))]
s=[];ctrl=[]
def run(name,skew,ax,dev=5,profile=0,tip=0,c=0,n=12,p=4):
 m=n*p;strip.m=m
 corners=np.array(list(product([-1,1],repeat=3)))
 x=np.repeat(w*((np.arange(n)+.5)/n-.5),p)
 y=np.tile(depth*((np.arange(p)+.5)/p-.5),n)
 L=strip.L=np.c_[T.repeat(m,axis=0),np.tile(1+x/R,3)]
 g0=.017
 gap=np.tile(g0+x*profile+abs(y)*tip,3)
 D=np.array([[float(q['Fx']),float(q['Fz']),1000*float(q['My'])/R]for q in a])
 idx=np.tile(np.arange(len(D)),8)
 tags=np.array([q['group']for q in b])[idx]
 eps=np.repeat(corners*.001*dev,len(a),axis=0)
 strip.errors=eps.repeat(m,axis=1)+np.tile(skew*x+ax*y,3)
 z,f,Q,it=strip.solve(K,c,gap,.020,np.zeros(2),D[idx])
 V=f.reshape(-1,3,m).sum(2)
 Ma=f.reshape(-1,3,m)@(R+x)
 edge=np.zeros(len(f))
 for dx,dy in product([w/2,-w/2],[depth/2,-depth/2]):
  v=z[:,:2]@T.T+z[:,2,None]*(1+dx/R)-eps-skew*dx-ax*dy
  edge=np.maximum(edge,(abs(v).max(1)-g0-dx*profile-abs(dy)*tip)*K/(w*depth))
 for group in ['foot','challenge','450','Q1']:
  mask=tags==group
  hi=mask&(abs(D[idx,2])>=.95*max(abs(D[idx,2][mask])))
  row=dict(name=name,group=group,skew=skew,ax=ax,dev=dev,profile=profile,tip=tip,c=c,n=n,p=p,N=sum(mask),NH=sum(hi),it=it)
  for metric,value in dict(force=abs(V).max(1),corner=edge,strip=abs(f).max(1)*m/(w*depth),shift=np.linalg.norm(z[:,:2],axis=1),guide=np.linalg.norm(Q,axis=1),Hshare=abs(Ma).max(1)/np.maximum(abs(Ma.sum(1)),1e-12)).items():
   j=np.argmax(np.where(hi if metric=='Hshare' else mask,value,-1));row[metric]=value[j]
   i=idx[j]
   ctrl.append(dict(name=name,group=group,metric=metric,value=value[j],idx=i,i=a[i]['i'],motor=a[i]['m'],share=a[i]['share'],corner=j//len(a),Fx=D[i,0],Fz=D[i,1],T=D[i,2]*R,dx=z[j,0],dz=z[j,1],theta=z[j,2]/R,Qx=Q[j,0],Qz=Q[j,1],F1=V[j,0],F2=V[j,1],F3=V[j,2],M1=Ma[j,0],M2=Ma[j,1],M3=Ma[j,2]))
  if group in ('foot','challenge'):print(name,group,*[round(float(row[k]),5)for k in ('force','corner','strip','shift','guide','Hshare')],flush=True)
  s.append(row)
  if name=='flat':
   ref=next(v for v in parse(k8('key/cases.csv'))if v['name']=='flatfree' and v['group']==group)
   for k,k2 in [('force','force'),('corner','edge'),('shift','shift')]:assert abs(row[k]-float(ref[k2]))<1e-5
 save('key9',s);save('keyWitness9',ctrl)
run('flat',0,0,p=1)
run('wide',0,0,8,p=1)
run('clean',0,0,2,p=1)
for h in (1,-1):
 for t in (0,.0006):
  run('skew'+str(h)+'_'+str(t),.001*h,.002,profile=t)
run('match',.0003,.0005,2)
run('guide',.001,.002,c=100000)
run('fine',.001,.002,n=20,p=8)
run('fineprof',.001,.002,n=20,p=8,profile=.0006)

