from predict import *
def encoder(X,R,q,n):
 # Reassemble body momentum with physical encoder increments and torque about g.
 omega=Rotation.from_matrix((R[1:]@R[:-1].swapaxes(-1,-2)).reshape(-1,3,3)).as_rotvec().reshape(-1,45,3)*100
 I=R@Ib@R.swapaxes(-1,-2)
 H=(.5*(I[1:]+I[:-1])@omega[...,None])[...,0].sum(1)
 dq=np.deg2rad(np.diff(q[:,cols],axis=0))*100
 H+=JR*n*np.sum(dq[...,None]*(.5*(R[1:,S]+R[:-1,S])@axis),axis=1)
 F=np.diff(np.diff(X,axis=0)*.1,axis=0)*100*mass[:,None]
 g=mass@X/M
 return F.sum(1),np.diff(H,axis=0)*1e5+np.cross(X[1:-1]-g[1:-1,None],F).sum(1)
out=[]
for n in (17,19):
 for mode in ('QS',f'V{n}'):
  ids=np.array(sorted(int(p.stem)for p in Path(mode).glob('*.npz')))
  for ix in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1):
   if len(ix)<3:continue
   z=read(mode,ix)
   X,R,q=map(z.get,('center','R','q'))
   F,T=encoder(X,R,q,n)
   ref=ret(X,R,n)[1:-1]
   for i,j in enumerate(ix[1:-1]):
    dgF=peak(ref[i,:135].reshape(45,3).sum(0)-F[i]);dgT=peak(ref[i,270:]-T[i])
    f,t,r=measure(mode,j)
    out.append(dict(n=n,mode=mode,tick=j,dgF=dgF,dgT=dgT,df=peak(f-F[i]),dh=peak(t-T[i])))
  a=[q for q in out if q['mode']==mode and q['n']==n]
  print(n,mode,len(a),max(q['dgF']for q in a),max(q['dgT']for q in a),max(q['df']for q in a),max(q['dh']for q in a))
save('encoder.csv',out)
