import numpy as np,csv,sys
from pathlib import Path
from scipy.spatial.transform import Rotation
base=Path(__file__).resolve().parent
root=Path('E:/Paraxis')
d=np.load(root/'M5F39_20261219/tensor.npz')
mass=d['grams']/1000;M=mass.sum();Ib=d['I']
cols=[0,1,2,3,6,7,8,9];ank=[4,5,10,11]
coef=np.load(root/'M5F38_20261219/mass/coeff.npz');axes=coef['axes']
S=[18,19,20,21,40,41,42,43];A=[8,9,10,11,30,31,32,33]
JR=.0001716;axis=d['R'][-1,:,1]
def rows(p):
 with Path(p).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def save(p,r):
 with Path(p).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def pack(n):
 folder=base/'land'/n
 tab=sorted(sum((rows(folder/f'check{i}.csv')for i in range(4)),[]),key=lambda r:int(r['tick']))
 tick=[int(r['tick']) for r in tab]
 assert tick==list(range(297))
 samples=[]
 for t in tick:
  with np.load(folder/f'{t}.npz')as v:samples.append([v[k] for k in ('center','R','cg')])
 zz=dict(tick=tick,center=np.array([x[0]for x in samples]),R=np.array([x[1]for x in samples]),cg=np.array([x[2]for x in samples]))
 for k,prefix in [('q','deg_'),('tau','')]:zz[k]=np.array([[float(r[prefix+q])for q in axes]for r in tab])
 save(folder/'check.csv',tab)
 np.savez_compressed(base/'land'/(n+'return.npz'),**zz)
def ret(X,R,n):
 # translational and angular inertia, positions in mm
 m=mass[:,None];g=mass@X/M
 U=R.swapaxes(-2,-1)
 w=Rotation.from_matrix((R[1:]@U[:-1]).reshape(-1,3,3)).as_rotvec().reshape(-1,45,3)*100
 I=R@Ib@U
 H=((I[1:]+I[:-1])@w[...,None])[...,0]*.5
 D=U[:,S]@R[:,A]
 spin=Rotation.from_matrix((D[1:]@D[:-1].swapaxes(-1,-2)).reshape(-1,3,3)).as_rotvec().reshape(-1,8,3)
 H[:,S]-=(.5*n*100*JR)*((R[1:,S]+R[:-1,S])@spin[...,None])[...,0]
 F=10*m*np.diff(X,n=2,axis=0)
 B=np.diff(H,axis=0)*1e5
 T=(np.cross(X[1:-1]-g[1:-1,None],F)+B).sum(1)
 return np.pad(np.column_stack([F.reshape(-1,135),B.reshape(-1,135),T]),((1,1),(0,0)))
def flat(v):return np.column_stack([v[k].reshape(len(v[k]),-1)for k in ['F','B','T']])
def assess(folder,name,n=17):
 z=np.load(base/folder/(name+'return.npz'));a=ret(z['center'],z['R'],n);u=flat(np.load(base/folder/(name+'_input.npz')))
 r=abs(np.column_stack([(a-u)[:,:135].reshape(-1,45,3).sum(1),(a-u)[:,270:]]))[1:-1]
 print(folder,name,'dF/dT',r[:,:3].max(),r[:,3:].max(),'bad',np.sum((r[:,:3].max(1)>1e-4)|(r[:,3:].max(1)>=.01)),'idx',r.max(1).argmax()+1,'group',np.max(abs(a-u)[:,135:270]))
if __name__=='__main__':
 for k in sys.argv[1:]:
  if k in ('J','K','L','M','N'):pack(k);assess('land',k,15 if k=='L' else 17)
  elif k=='R17':assess('spin',k)
  else:assess('exit',k)

