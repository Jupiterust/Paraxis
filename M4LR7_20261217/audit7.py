from joint7 import *
def extreme(bit):
 # Independent enumeration of the 3-D (a,b,ring) polytope, split by sliding direction.
 p,q=(.05,.30) if bit else (.30,.05)
 g=np.array([[1,0,0],[-1,0,1],[0,-1,0],[0,1,-1],[0,0,1],[0,0,-1]])
 h=np.array([p,p,q,q,.02*bit,.02*(1-bit)])
 import itertools
 a=[]
 for d0 in [-1,1]:
  C=np.vstack((g,[d0,-d0,0]));b0=np.r_[h,0]
  for idx in itertools.combinations(range(7),3):
   t=C[list(idx)]
   if abs(np.linalg.det(t))<.5:continue
   y=np.linalg.solve(t,b0[list(idx)])
   if max(C@y-b0)<1e-10:a.append(y)
 return np.unique(np.round(a,8),axis=0),g,h
def compare(i,mirror,u,a,b):
 # Build E via independent axis and implicit distance derivatives, original coordinates.
 if mirror:u=J@u;a,b=U@b,U@a
 errors=[];out=[]
 for side,j in [('L',0),('R',4)]:
  O=[0,125 if j else -125,0];w=u.reshape(8,6,-1)
  Q=[];rays0=[];Z0=[]
  for m,g in enumerate('CD'):
   t=[d0 for d0 in axes if d0['pose']==i and d0['side']==side and d0['group']==g]
   k=j+2*m;r=xyz(t[0],'r');s,e=[xyz(v,'u')for v in t];rays0.append(r)
   Q.append(np.linalg.solve([s,e,r],np.vstack((r@sk(s)@w[k,3:],r@sk(e)@w[k+1,3:],np.zeros(u.shape[1])))))
   v1,v2=[shift(O-P[l])[:3]@w[l]for l in (k,k+1)];m0=j//2+m
   vv=v1-np.outer(r,a[m0])
   errors.append(abs(vv-(v2-np.outer(r,b[m0]))).max());Z0.append(vv)
  c,g=rays0;dc,dg=Q;C=c*381.2954252;D=g*150;n=unit(np.cross(c,g))
  dn=(np.eye(3)-np.outer(n,n))@(sk(c)@dg-sk(g)@dc)/np.linalg.norm(np.cross(c,g))
  h=unit(D-C);l=np.linalg.norm(D-C);v0=(l*l+200.54955038**2-418.50420416**2)/(2*l)
  B0=C+h*v0-np.cross(n,h)*np.sqrt(200.54955038**2-v0*v0)
  H0=np.stack([unit(B0-C),unit(B0-D),n])
  c1=Z0[0]+381.2954252*dc;d1=Z0[1]+150*dg
  errors.append(abs(n@(Z0[0]-Z0[1])).max())
  dp=np.linalg.solve(H0,np.vstack((H0[0]@c1,H0[1]@d1,n@Z0[0]-B0@dn)))
  out.append(c1+(dp-c1)*533.8577669/200.54955038)
 return (Y@np.array(out)[::-1] if mirror else np.array(out)),max(errors)

from scipy.linalg import eigvalsh
from pathlib import Path
import hashlib,zipfile
old=Path('E:/Paraxis/M4LR6_20261216')
with zipfile.ZipFile(old/'L06_review.zip') as pack:
 for s in (old/'SHA256.txt').read_text().splitlines():
  h,path=s.split('  ',1);b=(old/path).read_bytes()
  assert b==pack.read(path) and hashlib.sha256(b).hexdigest().upper()==h
 print('L06 package verified',len(pack.namelist()))
# volume Jensen inequality for P2 T4 (affine geometry); sum integrated stress moment by centroid check
fechecks=[]
for file in Path('arm').glob('*.npz'):
 t=np.load(file);H=t['H'];M=t['M'];V=t['V'];C=t['C']
 compliance=np.eye(6)*2*1.33;compliance[:3,:3]=np.eye(3)*1.33-.33
 lower=np.sum((M.swapaxes(1,2)@(compliance/69000)@M)*V[:,None,None],axis=0)
 ev=eigvalsh(lower,H)
 assert ev.max()<1.00001 and ev.min()>.65
 fechecks.append(dict(name=file.name,max=ev.max(),min=ev.min(),minV=V.min(),res=float(t['res']),res2=float(t['res2'])))
wr('energy',fechecks)
rows=[];strength=[];history=[]
for tag,kw in options7.items():
 if not Path(tag+'.npz').is_file():continue
 sol=np.load(tag+'.npz')
 H,ear,x,K,U0=base(1.85,1e4,1e3)if tag=='soft'else base()
 for pose,i,j in poses:
  for m in [0,1]:
   ids=(sol['flip']==m)&(sol['ix']>=i)&(sol['ix']<j)
   u,f,q,W,a,b,tip,w,drag=[sol[k][...,ids]for k in ['u','f','q','W','a','b','tip','w','drag']]
   F=loads[:,i+15:j:16] if not m else J@loads[:,i:j:16]
   assert (sol['ix'][ids]==np.arange(i,j,16)).all()
   check,closure=compare(pose,m,u,a,b)
   err=abs(check-tip).max()
   H0=geometry(pose)[0];rr=geometry(pose)[2]
   Z=np.einsum('ij,ijk->ik',rr,H0.reshape(4,3,48))
   if m:Z=-U@Z@J
   R0=kin(pose,(0,0,0,0))[0];N=null_space(R0@J if m else R0)
   assert N.shape==(48,38)
   A=[];e0=0;free0=0
   for k,idx in enumerate(types):
    name=('B' if tag.startswith('round') else 'A')+idx if idx in kw.get('strength','') else idx
    d=np.load('arm/'+name+'_'+kw.get('h','2.4')+'.npz')
    R=trans(pose,m)[k,:3,:3];r=R[0];pt=P[k]-[0,-125 if k<4 else 125,0]-r*d['o'][0]
    B=np.block([[R,np.zeros((3,3))],[R@sk(pt),R]])
    ff=f[6*k:6*k+6]
    e0=max(e0,abs(B@ff-w[k]).max())
    free0=max(free0,abs(d['u']@(w[k,3:]+sk(d['o'])@w[k,:3])).max(),abs(w[k,3]).max())
    pad=np.diag([0,1,1,0,12/196,12/196])/(14*80000)if tag=='liner' else 0
    A.append(B.T@(d['H']+pad)@B)
   S=H+plate(kw.get('board',''))+block_diag(*A)
   K0=np.linalg.inv(S)
   us=N@np.linalg.solve(N.T@K0@N,N.T@(F-Z.T@q))
   res=abs(us-u).max();ff=abs(K0@us-f).max()
   R=K@(U0@f);R[:48]-=f;bal=abs(R.reshape(-1,6,ids.sum())[abs(x[:,1])>1e-7]).max()
   comp=[]
   for k in range(4):
    bit=int(k<2);V,G,h=extreme(bit)
    t=np.maximum(-.02*(1-bit),b[k]-(.30 if bit else .05))
    assert np.max(G@np.vstack([a[k],b[k],t])-h[:,None])<1e-7
    phi=(W[k]-q[k])*a[k]+q[k]*b[k]+drag[k]*abs(a[k]-b[k])
    ref=V[:,:2]@np.vstack([W[k]-q[k],q[k]])+abs(V[:,0:1]-V[:,1:2])*drag[k]
    comp.append(abs(phi-ref.min(0)).max())
   assert max(comp)<1e-7 and closure<1e-7 and err<1e-7 and res<1e-5 and ff<.0002 and bal<1e-5 and e0<1e-7 and free0<.0005
   rows.append(dict(tag=tag,pose=pose,flip=m,n=ids.sum(),tip=err,closure=closure,work=max(comp),u=res,F=ff,balance=bal,eye=e0,freeMoment=free0))
   T=np.abs((ear@f)[...,2,:].sum(3));M=T.max();mv=np.unravel_index(T.argmax(),T.shape)
   # one wing at tolerance, arc cut by straight strip
   l=.395;t0=.675;z0=2.055;r0=2.245
   for width in [1.2,.6]:
    t=width/2;area=t*np.sqrt(r0*r0-t*t)+r0*r0*np.arcsin(t/r0)-2*z0*t
    strength.append(dict(tag=tag,pose=pose,flip=m,T=M,motor=mot[mv[0]],ix=sol['ix'][ids][mv[-1]],width=width,stress=M*np.hypot(6*l/(width*t0*t0),np.sqrt(3)*1.5/(width*t0)),p=M/area))
   for L in (14,12,10):
    # minimum reaction at two edge stations and independent strip resultant audit
    F0=w[:,1:3];D0=np.stack([w[:,5],-w[:,4]],axis=1)
    F1=F0/2-D0/L;F2=F0/2+D0/L
    moment=norm(D0);low=norm(F1)+norm(F2)
    z,t=np.polynomial.legendre.leggauss(160);T=t*L/2
    R=F0[...,None]/L+6/L**2*z*D0[...,None]
    Q=norm(R.reshape(8,2,-1)).reshape(len(w),-1,len(t))@T
    assert max(abs(R@T-F0).max(),abs(R@(T*z*L/2)-D0).max())<1e-7
    peak=np.maximum(norm(F0/L+6*D0/L**2),norm(F0/L-6*D0/L**2))/14
    delta=abs(Q-sol['Q'][:,ids]).max() if L==14 else 0
    assert (Q-low).min()>-1e-6 and delta<.6
    history.append(dict(tag=tag,pose=pose,flip=m,L=L,edgeMin=low.max(),pMin=(4*moment/(14*L**2)).max(),peak=peak.max(),Q=Q.max(),Qdiff=delta,tiltRad=.04/L,M=moment.max(),floatAxial=abs(w[[1,3,4,6],0]).max(),z0=(abs(a-b)<1e-8).sum(),maxAxial=abs(w[:,0]).max()))
wr('audit',rows);wr('retention',strength);wr('strip',history)
print('checks',sum(t['n']for t in rows),{k:float(max(t[k] for t in rows))for k in ['tip','closure','work','u','F','balance','eye','freeMoment']})

