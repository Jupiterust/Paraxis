from flex6 import *
import hashlib,zipfile
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
pack=prev5/'L05_review.zip'
assert sha(pack)=='14F100B452D958094A4EF0402A0EC11CFB7267C73E94FE24D8CFCFF807713A09'
with zipfile.ZipFile(pack)as f:
 for l in (prev5/'SHA256.txt').read_text().splitlines():
  h,k=l.split('  ',1)
  assert sha(prev5/k)==h and f.read(k)==(prev5/k).read_bytes()
print('prior verified',len(f.namelist()))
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
rows=[]
for mask,tag in list(product([12,15],['nom','soft','drag15','drag1000']))+[(12,'flex')]:
 sol=np.load(str(mask)+tag+'.npz')
 base0=base(1.85,1e4,1e3)if tag=='soft'else base()
 H,ear,x,K,U0=base0;S=H+plate('');drag=float(tag[4:])if tag.startswith('drag')else 0
 for pose,i,j in poses:
  for m in [0,1]:
   S=H+plate('')+(arms(pose,m) if tag=='flex' else 0)
   ids=(sol['flip']==m)&(sol['ix']>=i)&(sol['ix']<j)
   u,f,q,W,a,b,tip,disp=[sol[k][...,ids]for k in ['u','f','q','W','a','b','tip','D']]
   F=loads[:,i+15:j:16] if not m else J@loads[:,i:j:16]
   check,closure=compare(pose,m,u,a,b)
   err=abs(check-tip).max()
   H0=geometry(pose)[0];rr=geometry(pose)[2]
   Z=np.einsum('ij,ijk->ik',rr,H0.reshape(4,3,48))
   if m:Z=-U@Z@J
   # independent nullspace from admissible velocities
   R0=kin(pose,(0,0,0,0))[0];N=null_space(R0@J if m else R0)
   K0=np.linalg.inv(S)
   us=N@np.linalg.solve(N.T@K0@N,N.T@(F-Z.T@q))
   res=abs(us-u).max();ff=abs(K0@us-f).max()
   R=K@disp;R[:48]-=f;bal=abs(R.reshape(-1,6,ids.sum())[abs(x[:,1])>1e-7]).max()
   comp=[]
   for k in range(4):
    bit=int(bool(mask&(8>>k)));V,G,h=extreme(bit)
    t=np.maximum(-.02*(1-bit),b[k]-(.30 if bit else .05))
    assert np.max(G@np.vstack([a[k],b[k],t])-h[:,None])<1e-7
    phi=(W[k]-q[k])*a[k]+q[k]*b[k]+drag*abs(a[k]-b[k])
    ref=V[:,:2]@np.vstack([W[k]-q[k],q[k]])+drag*abs(V[:,0:1]-V[:,1:2])
    comp.append(abs(phi-ref.min(0)).max())
   assert max(comp)<1e-7 and closure<1e-7 and err<1e-7 and res<1e-5 and ff<.0002 and bal<1e-5
   rows.append(dict(mask=mask,tag=tag,pose=pose,flip=m,n=ids.sum(),tip=err,closure=closure,work=max(comp),u=res,F=ff,balance=bal))
wr('audit',rows)
print('checks',sum(t['n']for t in rows),{k:float(max(t[k] for t in rows))for k in ['tip','closure','work','u','F','balance']})


