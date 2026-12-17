from chain import *
from scipy.linalg import null_space
from itertools import product
from collections import defaultdict
@lru_cache(None)
def rays(pose):
 B,T,r,G,W,G0=geometry(pose)
 eye=np.eye(48).reshape(8,6,48);dirs=[];N=[];cent=[]
 for side,j in [('L',0),('R',4)]:
  x=[shift([0,125 if j else -125,0]-P[i])[:3]@eye[i]for i in range(j,j+4)]
  cent.extend(x);c,g=r[j//2:j//2+2]
  n=unit(np.cross(c,g));N.append(n)
  for m,a in enumerate([c,g]):
   z=j+2*m;u,w=[xyz(t,'u') for t in axes if t['pose']==pose and t['side']==side and t['group']=='CD'[m]]
   v1=sk(u)@a;v2=sk(w)@a
   p1=-sk(a)@eye[z,3:];p2=-sk(a)@eye[z+1,3:]
   beta=np.linalg.pinv(np.stack([v1,-v2],axis=1))@(p2-p1)
   q=p1+np.outer(v1,beta[0]);assert abs(q-p2-np.outer(v2,beta[1])).max()<1e-8
   dirs.append(q)
 return np.array(cent),np.array(N),np.array(dirs)
@lru_cache(None)
def kin(pose,bits):
 B,T,r,G,W,G0=geometry(pose);H,N,Q=rays(pose)
 GG=[];TT=[]
 for s in range(2):
  i=s*2;c,g=r[i:i+2];dc,dg=Q[i:i+2];n=N[s]
  u,w=H[2*i+1-bits[i]],H[2*i+3-bits[i+1]]
  TT.append(n@(u-w))
  C=c*381.2954252;D=g*150;A=C-D;L=np.linalg.norm(A);t=-A/L
  a=(L**2+200.54955038**2-418.50420416**2)/(2*L)
  b=np.sqrt(200.54955038**2-a*a);a1=a*t-b*np.cross(n,t)
  dn=-np.outer(c,n@dc)-np.outer(g,n@dg)
  dn=np.linalg.solve(np.array([c,g,n]),np.array([-n@dc,-n@dg,np.zeros(48)]))
  dC=u+381.2954252*dc;dD=w+150*dg
  # differentiate two-circle intersection with located axial ends
  dL=t@(dD-dC);dt=(dD-dC-np.outer(t,dL))/L
  da=(1-a/L)*dL;db=-a/b*da
  dA=np.outer(t,da)+a*dt-np.outer(np.cross(n,t),db)-b*(sk(n)@dt-sk(t)@dn)
  GG.append(dC+533.8577669/200.54955038*dA)
 return np.vstack([bridge(pose,'rad'),TT]),np.array(GG)
def run(base,name,board,k,store=False):
 H,ear,X,K,U=base
 hp=plate(board);S=H+hp;rows=[]
 G=np.zeros((48,832));e=np.zeros((2,3,832));dr=np.zeros((10,832));reac=dr.copy()
 for pose,lo,hi in poses:
  for slot,bits in enumerate(product([0,1],repeat=4)):
   ix=np.arange(lo+slot,hi,16)
   assert all(tuple(int(v[8*a+2*j]['share']) for j in range(4))==bits for a in ix)
   C,tip=kin(pose,bits);f=loads[:,ix]
   M=C@S@C.T
   lam=np.linalg.solve(M+np.eye(10)/k,C@S@f)
   f2=f-C.T@lam;q=S@f2
   G[:,ix]=f2;e[:,:,ix]=tip@q;dr[:,ix]=C@q;reac[:,ix]=lam
   assert np.max(abs(dr[:,ix]-lam/k))<1e-8
 u=S@G;earq=ear@G
 flag=np.array([[m[1]=='3' or m[1]=='2' and z==1 for z in range(2)]for m in mot])[:,:,None,None,None]
 rr=np.where(flag,14.25,14.65)
 side=earq[:,:,:,:,:2,:];mean=side.mean(axis=3,keepdims=True)
 wall=mean+(side-mean)*(rr[...,None]/12.2)
 bend=norm(side)*(rr-12.2)*32*4.5/np.pi/(4.5**4-np.where(flag,2,3)**4)
 axial=abs(earq[:,:,:,:,2,:].sum(3))
 for pose,lo,hi in poses:
  l=slice(lo,hi);B,T,r,_,W,_=geometry(pose)
  gap=(B@u[:,l]).reshape(4,3,-1);slide=np.einsum('ij,ijk->ik',r,gap)
  ang=np.degrees(norm((W@u[:,l])[:,[0,2]]))
  extra=norm((G[:,l]-loads[:,l]).reshape(8,6,-1)[:,:3])
  ii=np.unravel_index(norm(wall[...,l]).argmax(),norm(wall[...,l]).shape)
  peak=lambda x:x.max(0).argmax()+lo
  rows.append(dict(seat=name,boards=board or 'stock',k=k,pose=pose,E=norm(e[:,:,l]).max(),id=peak(norm(e[:,:,l])),Dslide=abs(slide[1::2]).max(),Cslide=abs(slide[::2]).max(),Ddeg=ang[1::2].max(),
   Dgap=norm(dr[:8,l].reshape(4,2,-1))[1::2].max(),plane=abs(dr[8:,l]).max(),reaction=extra.max(),rid=peak(extra),pr=abs(reac[8:,l]).max(),
   wall=norm(wall[...,l]).max()/8.4,station=mot[ii[0]]+'_'+str(110+60*ii[1]),wid=lo+ii[-1],bend=bend[...,l].max(),axial=axial[...,l].max(),
   L3=norm(u[12:15,l]).max(),L4=norm(u[18:21,l]).max(),L3deg=np.degrees(norm(u[15:18,l])).max(),L4deg=np.degrees(norm(u[21:24,l])).max()))
 if store:
  np.savez_compressed(store,H=H,Hp=hp,X=X,K=K,D=U@G,f2=G,u=u,ear=earq,wall=wall,reac=reac,E=e)
 return rows,e
if __name__=='__main__':
 rows=[]
 for h in [2.5,1.85]:
  for a in ['','3','4','34']:
   tag='V'+a if a else 'I';base=support(a,h)
   for k in ([np.inf]if h==2.5 else [100,1000,10000,np.inf]):
    for keys in (['','L1R2','L1R1','L1R2L4R3','L1R1L4R4','L1L2L3L4R1R2R3R4'] if h==1.85 and k==np.inf else ['']):
     store=tag+('p'if keys else '') if a in ['','3'] and h==1.85 and k==np.inf and keys in ['','L1R2'] else False
     r,e=run(base,tag,keys,k,store)
     if not keys:ref=e
     for m,(_,i,j)in zip(r,poses):
      m.update(h=h,delta=norm(e[:,:,i:j]-ref[:,:,i:j]).max())
     rows+=r
   if a in ['','3'] and h==1.85:calc(base,tag,'pair',0,store=tag+'free')
 wr('float',rows)

