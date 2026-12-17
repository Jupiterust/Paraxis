from float5 import *
from scipy.linalg import solve
rows=[]
for tag in ['I','V3','Ip','V3p']:
 z=np.load(tag+'.npz');S=z['H']+z['Hp'];u=z['u'];q=z['f2'];ear=support('3'if 'V' in tag else '')[1]
 for pose,i,j in poses:
  B,T,r,_,W,_=geometry(pose);Z=np.einsum('ij,ijk->ik',r,B.reshape(4,3,48))
  for slot,bits in enumerate(product([0,1],repeat=4)):
   ix=np.arange(i+slot,j,16);C,t=kin(pose,bits);f=loads[:,ix]
   K=np.linalg.inv(S);eq=Z[1]@u[:,ix];ground=Z[1:2]
   for gap in [.15,.20]:
    F=q[:,ix].copy();N=np.zeros(len(ix))
    for sign in [-1,1]:
     sel=sign*eq>gap
     if not sel.any():continue
     A=np.vstack([C,sign*ground])
     R=np.block([[K,A.T],[A,np.zeros((11,11))]])
     Q=np.vstack([f[:,sel],np.zeros((10,sel.sum())),np.full((1,sel.sum()),gap)])
     X=solve(R,Q);assert np.min(X[-1])>0
     assert abs(R@X-Q).max()<1e-5
     F[:,sel]=K@X[:48];N[sel]=X[-1]
    U=S@F;D=Z@U;assert abs(D).max()<=gap+1e-7
    raw=ear@F;ax=raw[...,2,:].sum(3)*np.array([1,-1])[None,:,None,None]
    M=[];cross=[]
    for m in range(8):
     n=m//2;arm=89 if m%2==0 else 73;O=np.array([0,125 if m>3 else -125,0])
     eye=shift(P[m]-O-arm*r[n]).T@F[6*m:6*m+6]
     M.append(norm(eye[3:])/1000)
     if m%2!=bits[n]:
      # odd zero-based branch is locator for bit 0
      continue
     cross.append(abs(r[n]@eye[:3]))
    M=np.array(M);peak=norm(t@U).max();force=norm(F.reshape(8,6,-1)[:,:3]).max()
    record=next(q0 for q0 in rd('stops')if q0['pose']==pose and int(q0['mask'])==slot and q0['tag']==tag and float(q0['gap'])==gap)
    assert max(abs(float(record[k])-v0)for k,v0 in [('Nmax',N.max()),('E',peak),('maxF',force)])<1e-5
    rows.append(dict(tag=tag,pose=pose,mask=slot,gap=gap,N=N.max(),E=peak,F=force,M=M.max(),Mmotor=mot[M.max(1).argmax()],Mcase=ix[M.max(0).argmax()],pos=ax.max(),neg=ax.min(),absax=abs(ax).max(),id=ix[abs(ax).reshape(-1,len(ix)).max(0).argmax()],floatF=np.array(cross).max()))
wr('contact',rows)
for tag in ['I','V3']:
 for mask in [None,14]:
  for gap in [.20,.15]:
   z1=[t for t in rows if t['tag']==tag and t['gap']==gap and (mask is None or t['mask']==mask)]
   print(tag,mask,gap,*[round(max(t[k]for t in z1),4)for k in ['N','E','F','M','pos','absax','floatF']],min(t['neg']for t in z1))

