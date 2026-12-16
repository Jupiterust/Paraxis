from pathlib import Path
import numpy as np, csv, json, hashlib
from itertools import product
from math import pi
base=Path(__file__).resolve().parent
archive=Path('E:/Paraxis')
log={}
def read(path,sha):
 data=path.read_bytes();sig=hashlib.sha256(data).hexdigest().upper()
 assert sig==sha
 log[path.relative_to(archive).as_posix()]=sig
 return data.decode('utf-8-sig')
def source(i,sha):
 p=archive/f'M4K2R{i}_20261216'
 idx={k:h for h,k in (l.split('  ',1) for l in read(p/'SHA256.txt',sha).splitlines())}
 return lambda f: read(p/f,idx[f])
def parse(s):return list(csv.DictReader(s.splitlines()))
def write(f,data):
 with (base/f).open('w',encoding='utf-8-sig',newline='') as a:
  t=csv.DictWriter(a,fieldnames=data[0].keys());t.writeheader();t.writerows(data)
k6=source(5,'81C3FC1310F979E54D5DC6AB50453F3219CCCF2AE291D609A491B0BB4672ECBC')
k5=source(4,'C2A70D675AFD107D588B6E9332319A6EB6AAE946BD093671DAE645608246FE5A')
k3=source(2,'462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
k7=source(6,'9D2F601F21193283507340A704C7AEC177B7902D6E3DE2D2F05045441EB75C75')
for f in ['flange/flange7.py','flange/REPORT.md','adapter.csv']:k7(f)
ref=parse(k7('flange/results.csv'))
old=parse(k6('joint/keys.csv'));k6('joint/guide.py');k6('joint/guide.log');k6('joint/joint6.py');k5('keysU.py')
data=parse(k3('flange.csv'));groups=parse(k5('loads5.csv'))
(base/'sources.json').write_text(json.dumps(log,indent=2))
assert len(groups)==len(data)==1408
for r,w in zip(data,groups):
 assert all(r[l]==w[l]for l in ['i','m','share','j'])
def norm(d):return np.linalg.norm(d,axis=-1)
def turn(a):return np.stack((a[...,1],-a[...,0]),axis=-1)
def get(k):return np.array([[float(q[k+c])for c in 'xyz']for q in data])
F=get('F');M=get('M')*1000-np.cross([0,1,0],F)
R=17.4
aa=np.deg2rad([90,210,330])
rad=np.stack((np.cos(aa),np.sin(aa)),axis=1)
L=np.column_stack([turn(rad).repeat(2,axis=0),np.tile([16.5,18.3],3)/R])
angles=np.arange(6)*pi/3
p=16*np.stack((np.cos(angles),np.sin(angles)),axis=1)
A=pi*(22**2-10.3**2-6*2.15**2)-3*(4.96*4.46-(4-pi)*.4**2)
I=pi*(22**4-10.3**4-6*2.15**4-12*16**2*2.15**2)/4-1.5*4.96*4.46*(R**2+(4.96**2+4.46**2)/12)
Z=np.array(list(product([-1,1],repeat=6)))
loss=max((Z.sum(1)+22*A*norm(Z@p)/I)/6)
ix=np.tile(np.arange(len(F)),8)
errors=np.array(list(product([-.005,.005],repeat=3))).repeat(len(F),axis=0).repeat(2,axis=1)
tags=np.array([g['group'] for g in groups])[ix]
D=np.column_stack([F[:,::2],M[:,1]/R])[ix]
# Convex normal compliance with central radial deadband. Damped tangent updates. 
def solve(K,C,g,gap,off,D):
 z=np.zeros_like(D);z[:,2]=np.sign(D[:,2])*g.mean()
 allid=np.arange(len(z))
 ids=allid
 def calc(x,ids):
  u=x@L.T-errors[ids]
  a=u-u.clip(-g,g)
  v=x[:,:2]-off
  s=np.maximum(norm(v),1e-30);n=v/s[:,None];b=np.maximum(s-gap,0)
  E=(a*a).sum(1)*K/(2*m)+C/2*b*b-(D[ids]*x).sum(1)
  return E,a,n,b,s
 for step in range(600):
  x=z[ids]
  E,a,n,b,s=calc(x,ids)
  J=(a!=0).astype(float).reshape(-1,3*m)@np.einsum('ki,kj->kij',L,L).reshape(3*m,9)
  J=J.reshape(-1,3,3)*K/m
  J[:,:2,:2]+=C*((b/s)[:,None,None]*np.eye(2)+((b>0)*gap/s)[:,None,None]*n[:,:,None]*n[:,None,:])
  d=a@L*(K/m)-D[ids];d[:,:2]+=C*b[:,None]*n
  good=norm(d)<1e-7
  if good.all(): break
  J=J[~good];d=d[~good];ids=ids[~good];E=E[~good];x=x[~good]
  # damping only when active set deficient
  defic=np.linalg.matrix_rank(J)<3
  J[defic]+=np.eye(3)*K*.002
  direction=np.linalg.solve(J,-d[...,None])[...,0]
  slope=(d*direction).sum(1)
  for line in range(40):
   y=x+direction;En=calc(y,ids)[0]
   fail=En>E+1e-4*slope+1e-12
   if not fail.any():break
   direction[fail]*=.5;slope[fail]*=.5
  assert not fail.any() and (slope<0).all()
  z[ids]=y
 else: raise ValueError((step,len(ids),ids[:3],norm(d).max()))
 E,a,n,b,s=calc(z,allid)
 f=a*(K/m);Q=C*b[:,None]*n
 res=f@L-D;res[:,:2]+=Q
 assert np.max(norm(res))<1.01e-7
 return z,f,Q,step
store=[];wit=[];allerr=errors[:,::2].copy()
def run(tag,r0=17.4,g0=.020,slope=0,m0=12,K=80000,h=.020,C=100000,dev=5,tilt=0,e=(0.,0.),width=3.6):
 global m,R,L,errors
 m=m0;R=r0
 rr=np.tile(R+width*((np.arange(m)+.5)/m-.5),3)
 L=np.column_stack([turn(rad).repeat(m,axis=0),rr/R])
 g=g0+(rr-R)*slope
 Dm=D.copy();Dm[:,2]*=17.4/R
 errors=np.repeat(allerr*dev/5,m,axis=1)+tilt*(rr-R)
 x,f,Q,n=solve(K,C,g,h,e,Dm)
 y,fr,Qr,n2=solve(K,C,g,h,e,Dm*[1,1,-1])
 def metrics(x,f,Q):
  a=x[:,2]/R
  mean=x[:,:2]@turn(rad).T+R*a[:,None]-allerr*dev/5
  edge=np.stack([mean+i*(a[:,None]-tilt)for i in [-width/2,width/2]],-1)
  P=(abs(edge)-[g0-slope*width/2,g0+slope*width/2]).clip(0).max((1,2))*K/(width*2.4)
  V=f.reshape(-1,3,m).sum(2)
  return dict(force=abs(V).max(1),edge=P,band=abs(f).max(1)*m/(width*2.4),guide=norm(Q),angle=np.rad2deg(abs(a)),shift=norm(x[:,:2]))
 w=metrics(x,f,Q);rev=metrics(y,fr,Qr)
 for q in ['force','edge','guide']:w['rev_'+q]=rev[q]
 w['span']=np.rad2deg(abs(x[:,2]-y[:,2])/R)
 for tg in ['foot','Q1','450','challenge']:
  c=np.flatnonzero(tags==tg)
  a=dict(name=tag,group=tg,width=width,R=R,g=g0,slope=slope,m=m,K=K,h=h,C=C,dev=dev,tilt=tilt,ex=e[0],ez=e[1])
  for key,v in w.items():
   j=c[v[c].argmax()];a[key]=v[j]
   if key in ['force','edge','span','guide','rev_force','rev_edge']:
    i=ix[j];r=data[i];idx=j//len(data);sgn=-1 if key.startswith('rev') else 1
    z,b,t=(x,f,Q) if sgn==1 else (y,fr,Qr)
    V=b[j].reshape(3,m).sum(1)
    wit.append(dict(name=tag,group=tg,metric=key,value=v[j],idx=i,orig=r['i'],motor=r['m'],share=r['share'],corner=idx,s=sgn,Fx=Dm[j,0],Fz=Dm[j,1],T=sgn*Dm[j,2]*R,dx=z[j,0],dz=z[j,1],theta=z[j,2]/R,other=(x if sgn==-1 else y)[j,2]/R,Qx=t[j,0],Qz=t[j,1],F1=V[0],F2=V[1],F3=V[2]))
  if tag=='ref':
   z=next(y for y in ref if y['group']==tg and y['name']=='combo')
   for k,v in zip(['force','band','guide','angle','shift','span'],['peak','strip','locator','theta','shift','reversal']):assert abs(a[k]-float(z[v]))<1e-6
  store.append(a)
  if tg in ['foot','challenge']:print(tag,tg,n,n2,*[round(a[x],5) for x in w],flush=True)
def export():
 write('cases.csv',store);write('witness.csv',wit)
run('ref',m0=2)
run('base')
run('relief',17.4,.017,.0012)
run('move',18.2)
run('both',18.2,.017,.0012)
def alt(name,**kwargs):
 args=dict(r0=17.62,g0=.017,slope=.0006,width=3.48,K=80000*3.48/3.6)
 args.update(kwargs)
 run(name,**args)
alt('short')
alt('fine',m0=32)
alt('zero',dev=0)
alt('lo',K=20000*3.48/3.6)
alt('hi',K=200000*3.48/3.6)
alt('sameK',K=80000)
alt('cold',g0=.020,h=.028,dev=7,e=(-.005,0.))
alt('hot',g0=.014,h=.012,dev=7,e=(.005,0.))
for i in [-1,1]:alt('skew'+str(i),tilt=i*.001)
alt('shortOnly',h=.070)
alt('close',g0=.015)
alt('flat',slope=0)
alt('relief8',slope=.0008)
alt('relief4',slope=.0004)
alt('relief10',slope=.001)
alt('relief12',slope=.0012)
alt('hotNoGuide',g0=.014,h=.062,dev=7,e=(.005,0.))
alt('noRing',C=0)
alt('shortcold',g0=.020,h=.078,dev=7,e=(-.005,0.))
alt('tightfree',g0=.014,h=.062,dev=7,e=(.005,0.),tilt=-.001)
alt('noshift',r0=17.4,width=3.6,K=80000,h=.07)
alt('flatfree',slope=0,C=0)
alt('zeroBase',r0=17.4,g0=.020,slope=0,width=3.6,K=80000,dev=0)
export()
