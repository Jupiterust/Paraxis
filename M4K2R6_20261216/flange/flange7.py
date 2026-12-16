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
 z=np.zeros_like(D)
 allid=np.arange(len(z))
 ids=allid
 def calc(x,ids):
  u=x@L.T-errors[ids]
  a=u-u.clip(-g,g)
  v=x[:,:2]-off
  s=np.maximum(norm(v),1e-30);n=v/s[:,None];b=np.maximum(s-gap,0)
  E=(a*a).sum(1)*K/4+C/2*b*b-(D[ids]*x).sum(1)
  return E,a,n,b,s
 for step in range(200):
  x=z[ids]
  E,a,n,b,s=calc(x,ids)
  J=(a!=0).astype(float).reshape(-1,6)@np.einsum('ki,kj->kij',L,L).reshape(6,9)
  J=J.reshape(-1,3,3)*K/2
  J[:,:2,:2]+=C*((b/s)[:,None,None]*np.eye(2)+((b>0)*gap/s)[:,None,None]*n[:,:,None]*n[:,None,:])
  d=a@L*(K/2)-D[ids];d[:,:2]+=C*b[:,None]*n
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
 f=a*(K/2);Q=C*b[:,None]*n
 res=f@L-D;res[:,:2]+=Q
 assert np.max(norm(res))<1.01e-7
 return z,f,Q,step
outs=[];wit=[]
def run(name,g,gap,C,K=80000,off=(0.,0.)):
 x,f,Q,step=solve(K,C,g,gap,off,D)
 x2,_,_,step2=solve(K,C,g,gap,off,D*[1,1,-1])
 H=f@L[:,:2]
 B=M[ix,::2]-1.2*turn(H)-.75*turn(Q)
 seal=(abs(F[ix,1])+22*A*norm(B)/I)/6
 sh=np.abs(x[:,2])/R
 T=np.rad2deg(np.abs(x[:,2]-x2[:,2])/R)
 ext=abs(F[ix,1,None]/6-B@turn(p).T/(3*16**2)).max(1)
 bolt=norm(x[:,None,:2]+x[:,2,None,None]/R*turn(p)).max(1)
 face=abs(f.reshape(-1,3,2).sum(-1)).max(1)
 w=dict(peak=face,strip=abs(f).max(1)/4.32,locator=norm(Q),theta=np.rad2deg(sh),shift=norm(x[:,:2]),seal=seal,init=seal/(.85*(1-.05*loss)),weak=seal/(.75*(1-.10*loss)),ext=ext,reversal=T,bolt_used=bolt,radial_used=abs(x[:,:2]@rad.T).max(1)+2.21*sh)
 for tag in ('foot','Q1','450','challenge'):
  c=np.flatnonzero(tags==tag)
  u=dict(name=name,g=g,gap=gap,C=C,K=K,ex=off[0],ez=off[1],group=tag,active=int((w['locator'][c]>1e-6).sum()),num=len(c))
  for key,v in w.items():
   a=c[np.argmax(v[c])];u[key]=v[a]
   if key in ['peak','locator','init','reversal','strip','shift']:
    t=data[ix[a]]
    wit.append(dict(**{j:u[j] for j in ['name','group']},mode=key,idx=ix[a],i=t['i'],m=t['m'],share=t['share'],corner=a//len(F),Fx=D[a,0],Fz=D[a,1],My=D[a,2]*R,dx=x[a,0],dz=x[a,1],theta=x[a,2]/R,rev_theta=x2[a,2]/R,Qx=Q[a,0],Qz=Q[a,1],**{f'f{j+1}':val for j,val in enumerate(f[a])}))
  if name=='old':
   r=next(v for v in old if v['group']==tag and v['K']=='80000' and v['C']=='0' and v['g']=='0.03')
   for key in ['peak','strip','locator','theta','shift','seal','ext','bolt_used']:assert abs(u[key]-float(r[key]))<1e-5,(key,u[key],r[key])
  outs.append(u)
  if tag in ['foot','challenge','Q1']:print(name,tag,step,step2,u['active'],*[round(u[key],5)for key in ['peak','strip','locator','shift','theta','reversal','init']],flush=True)
for t in [('old',.030,.070,100000),('ring',.030,.020,100000),('key',.020,.070,100000),('combo',.020,.020,100000),('loose',.025,.025,100000),('tight',.015,.015,100000),('soft',.020,.020,20000),('lowK',.020,.020,100000,20000),('highK',.020,.020,100000,200000)]:
 run(*t)
for h,xy in enumerate([(.005,0),(-.005,0),(0,.005),(0,-.005)]):run('offset'+str(h),.020,.020,100000,off=xy)
write('results.csv',outs);write('witness.csv',wit)

