from base5 import *
from functools import lru_cache
poses=[('II_L_080',0,768),('Q1_K012',768,800),('Wheel_450',800,832)]
axes=rd(str(d/'precision/I_axes'));gains=rd(str(d/'precision/I_gains'))
mount=json.loads((root/'M4L_20261216/motors.json').read_bytes())
hp=np.load('motor/H2.2.npz')
def plate(keys):
 out=[]
 for k in mot:
  B=np.kron(np.eye(2),np.array(mount[k])[:3,:3])
  out.append(B@hp['P3' if k in keys else 'stock']@B.T)
 return block_diag(*out)
norm=lambda x:np.linalg.norm(x,axis=-2)
unit=lambda v:v/np.linalg.norm(v)
def sk(x):
 a,b,c=x;return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
xyz=lambda q,p:np.array([float(q[p+a])for a in 'xyz'])
@lru_cache(None)
def geometry(pose):
 F=np.eye(48).reshape(8,6,48);B=[];planes=[];Es=[];dirs=[];arms=[];projs=[]
 for s,i in [('L',0),('R',4)]:
  h=[];rays=[];dr=[]
  for j in range(4):
   r=next(q for q in axes if q['side']==s and q['pose']==pose and int(q['m'])==j+1)
   u=xyz(r,'u');ray=xyz(r,'r')
   h.append(shift([0,125 if i else -125,0]-P[i+j])[:3]@F[i+j])
   if j%2==0:pair=[u];continue
   T=np.vstack([pair[0],u,ray])
   right=np.vstack([ray@sk(a)@F[i+j-1+l,3:]for l,a in enumerate(T[:2])]+[np.zeros(48)])
   dr.append(np.linalg.solve(T,right));rays.append(ray);dirs.append(ray)
   B.append(h[-2]-h[-1])
   arms.append(F[i+j-1,3:]-F[i+j,3:])
  c,g=rays;dc,dg=dr;C=c*381.2954252;G=g*150
  n=unit(np.cross(c,g));dn=(np.eye(3)-np.outer(n,n))@(sk(c)@dg-sk(g)@dc)/np.linalg.norm(np.cross(c,g))
  l=np.linalg.norm(G-C);e=(G-C)/l;a=(l*l+200.54955038**2-418.50420416**2)/(2*l)
  A=C+a*e-np.cross(n,e)*np.sqrt(200.54955038**2-a*a)
  J=np.array([unit(A-C),unit(A-G),n])
  hc=(h[0]+h[1])/2;hd=(h[2]+h[3])/2
  planes.append(n@(hc-hd))
  def tip(vc,vg):
   ca=vc+381.2954252*dc;ga=vg+150*dg
   p=np.linalg.solve(J,np.array([J[0]@ca,J[1]@ga,n@vc-A@dn]))
   return ca+(p-ca)*533.8577669/200.54955038
  E=tip(hc,hd);avg=tip((hc+hd)/2,(hc+hd)/2)
  assert np.max(abs(avg[:,6*i:6*i+24]-np.array([xyz(q,'') for q in gains if q['side']==s and q['pose']==pose]).T))<1e-5
  Es.append(E);projs.append(avg)
 return np.vstack(B),np.array(planes),np.array(dirs),np.array(Es),np.array(arms),np.array(projs)
def bridge(pose,mode):
 B,T,r,*_=geometry(pose)
 if mode=='rad':
  S=[]
  for a in r:
   e=unit(np.cross([0,1,0],a));S.append(np.stack([e,np.cross(a,e)]))
  return block_diag(*S)@B
 return np.vstack([B,T]) if mode=='plane' else B
def calc(base,key,mode,k,plates='',store=False):
 H,ear,X,K,J=base
 Hp=plate(plates) if plates!='none' else np.zeros((48,48))
 S=H+Hp;rows=[];sol=[];all_ear=[];all_w=[]
 for pose,i,j in poses:
  B,T,r,G,W,G0=geometry(pose);C=bridge(pose,mode);f=loads[:,i:j]
  M=C@S@C.T
  lam=np.zeros((len(C),j-i)) if k==0 else np.linalg.solve(M+np.eye(len(C))/k,C@S@f)
  f2=f-C.T@lam;u=S@f2
  err=np.max(abs(C@u-lam/k)) if k else 0.
  assert err<1e-8
  q=(B@u).reshape(4,3,-1);a=np.einsum('ij,ijk->ik',r,q);rad=norm(q-r[:,:,None]*a[:,None])
  E=norm(G@u);ang=np.degrees(norm((W@u)[:,[0,2]]))
  earq=ear@f2
  flag=np.array([[m[1]=='3' or m[1]=='2' and z==1 for z in range(2)]for m in mot])[:,:,None,None,None]
  rr=np.where(flag,14.25,14.65)
  side=earq[:,:,:,:,:2,:];mean=side.mean(axis=3,keepdims=True)
  wall=mean+(side-mean)*(rr[...,None]/12.2)
  bend=norm(side)*(rr-12.2)*32*4.5/np.pi/(4.5**4-np.where(flag,2,3)**4)
  axial=abs(earq[:,:,:,:,2,:].sum(3))
  y=norm(q);D=y[1::2];idx=np.unravel_index(norm(wall).argmax(),norm(wall).shape)
  rows.append(dict(key=key,plate=plates or 'stock',mode=mode,k=k,pose=pose,
   C=y[::2].max(),D=D.max(),Dr=rad[1::2].max(),Da=abs(a[1::2]).max(),plane=abs(T@u).max(),Ddeg=ang[1::2].max(),
   E=E.max(),Eid=i+E.max(0).argmax(),project=norm(G0@u).max(),reaction=norm((f2-f).reshape(8,6,-1)[:,:3]).max(),postF=norm(f2.reshape(8,6,-1)[:,:3]).max(),
   wall=norm(wall).max()/8.4,bar=mot[idx[0]],angle=110+60*idx[1],sample=i+idx[-1],bend=bend.max(),axial=axial.max(),err=err,
   L3=norm(u[12:15]).max(),L4=norm(u[18:21]).max(),work=(u*f).sum(0).max(),cond=np.linalg.cond(M)))
  if store:
   sol.append((u,f2));all_ear.append(earq);all_w.append(wall)
 if store:
  u,f2=[np.concatenate(t,axis=-1) for t in zip(*sol)]
  np.savez_compressed(store,u=u,f2=f2,H=H,Hp=Hp,X=X,K=K,D=J@f2,ear=np.concatenate(all_ear,-1),wall=np.concatenate(all_w,-1))
 return rows
if __name__=='__main__':
 rows=[]
 for idx,n in enumerate(['','3','4','34']):
  label='V'+n if n else 'I'
  for h in [2.5,1.85]:
   base=support(n,h)
   for mode,k in [('pair',0),('pair',1000),('plane',float('inf'))]:
    rows+=calc(base,label+'_'+str(h),mode,k)
   if h==2.5:continue
   for mode in ['rad','pair','plane']:
    for k in [100,1000,10000,np.inf]:rows+=calc(base,label,mode,k)
   for ps in ['L1R2','L1R1','L1R2L4R3','L1R1L4R4','L1L2L3L4R1R2R3R4']:
    rows+=calc(base,label,'plane',np.inf,ps)
  print(label,len(rows),flush=True)
 wr('summary',rows)

