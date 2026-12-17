from solve11 import *
import hashlib
files=[]
for root,names in ((p,['arm/RC2.step','arm/RC2_2.4.npz','eyes10.csv']),(Path('E:/Paraxis/M4LR7_20261217'),['arm/fe.py','joint7.py']),(Path('E:/Paraxis/M4L_20261216'),['load/REPORT.md'])):
 for name in names:
  b=(root/name).read_bytes();sh=hashlib.sha256(b).hexdigest().upper()
  ok=(root/'SHA256.txt').exists() and sh+'  '+name in (root/'SHA256.txt').read_text(encoding='utf-8-sig')
  if root==p:assert ok
  files.append(dict(source=root.as_posix()+'/'+name,size=len(b),sha256=sh,listed=int(ok)))
save('input11',files)
sol=np.load('map.npz');field=np.load('fields.npz')
w,F,G,U=[sol[k]for k in ('w','F','g','x')]
u=field['ub'].T
X=np.linalg.solve(D.T@(A[:,None]*D),D.T@(A[:,None]*u.T)).T
rows=[]
for i,t in enumerate(read('contact')):
 gap=float(t['clearance'])+float(t['relief'])*(P[:,0]/7)**2
 N=F[i]
 Fc=np.sum(N[:,None]*n,0)
 Mc=np.sum(N[:,None]*np.cross(P,n),0)
 bal=np.max(abs(np.r_[Fc[1:],Mc[1:]]-w[i,[1,2,4,5]]))
 k=float(t['k'])
 Ptest=k*np.maximum(0.,D@U[i]-gap-u[i])
 err=abs(Ptest-N/A).max()
 assert err<1.e-6 and bal<1.e-6
 axis=U[i]-X[i]
 nbands=[]
 for mask in [P[:,0]<0,P[:,0]>=0]:
  R=N[mask];v=abs(P[mask,0])
  ix=np.argsort(-v);nbands.append(7.-v[ix[np.searchsorted(np.cumsum(R[ix]),.90*R.sum())]])
 rows.append(dict(i=i,tag=t['tag'],load=t['load'],shift=np.linalg.norm(axis[:2]),relative_mrad=np.linalg.norm(axis[2:])*1000,bore_mrad=np.linalg.norm(X[i,2:])*1000,warp=max(abs(u[i]-D@X[i])),peakErr=err,forceErr=bal,gmin=min(G[i]),Nmin=min(N),b90neg=nbands[0],b90pos=nbands[1]))
save('audit11',rows)
print('H eigmin',np.linalg.eigvalsh(H).min(),'p_err',max(a['peakErr']for a in rows),'balance',max(a['forceErr']for a in rows))
for i in [21,22,23,24,25,26,27,89]:print(i,*[round(rows[i][k],4)for k in ['relative_mrad','bore_mrad','warp','b90neg','b90pos']])
