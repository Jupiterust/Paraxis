from continuity import *
import physics
physics.JR=JR*1.1
from scipy.sparse.linalg import LinearOperator,gmres
p=base/'joint'
z=dict(np.load(p/'T_in.npz'))
for l in range(4):
 n=17 if l<2 else 19
 s=slice(5*l,5*l+5);X=z['center'][s];R=z['R'][s]
 D=np.stack([np.load(p/f'T{5*l+i}.npy')for i in range(1,4)])
 u=ret(X,R,n)[1:-1]
 def motion(y):
  dz=np.einsum('nij,nj->ni',D,y.reshape(3,-1))
  dx=X.copy();rx=R.copy()
  dx[1:-1]+=dz[:,:135].reshape(-1,45,3)
  rx[1:-1]=Rotation.from_rotvec(dz[:,135:].reshape(-1,3)).as_matrix().reshape(3,45,3,3)@R[1:-1]
  return ret(dx,rx,n)[1:-1]
 def dot(y):
  return y-(motion(y)-motion(-y)).ravel()*.5
 y0=z['input'][s][1:-1]
 rhs=(u-y0).ravel()
 a,code=gmres(LinearOperator((819,819),matvec=dot,dtype=float),rhs,atol=1e-7,rtol=1e-7,maxiter=5)
 print(n,l,code,peak(rhs),peak(a),peak(motion(a)-y0-a.reshape(3,-1)));y0+=a.reshape(3,-1)
np.savez(p/'V_in.npz',**z)
for ext in ['plan.csv','grid.npy']:(p/('V_'+ext)).write_bytes((p/('T_'+ext)).read_bytes())
