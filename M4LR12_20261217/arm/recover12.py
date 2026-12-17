# Adapted from R11 recover11.py. One R5 factorization for all three grids.
from condense12 import *
p=Path('E:/Paraxis/M4LR10_20261217')
import skfem as sk
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import splu
def rigid(p):
 x,y,z=p;return np.c_[np.eye(3),[[0,z,-y],[-z,0,x],[y,-x,0]]]
q=np.load(prev/'mesh.npz');fixed,nodes,wrhs=[q[k]for k in ('fixed','nodes','wrhs')]
m=sk.MeshTet(q['points'],q['t'])
b=sk.Basis(m,sk.ElementVector(sk.ElementTetP2()),intorder=2)
free=np.setdiff1d(np.arange(b.N),fixed);o=np.r_[89,0,0]
B=np.vstack([rigid(b.doflocs[:,k]-o)for k in fixed[::3]])
C=m.p[:,m.t].mean(1).T
r=np.load(p/'arm/RC2_2.4.npz')
assert np.max(abs(C-r['C']))<1e-6
lam,mu=lame_parameters(69000.,.33)
K=sk.asm(linear_elasticity(lam,mu),b).tocsc()
lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
maps=[np.load('map%d.npz'%j)for j in (32,24,40)]
w,F=[np.vstack([x[key]for x in maps]).T for key in ('w','fo')]
contacts=[dict(grid=j,**x) for j in (32,24,40) for x in read('contact%d.csv'%j)]
rhs=np.zeros((b.N,len(w.T)));rhs[nodes]=n[:,:,None]*F[:,None,:];rhs[nodes.ravel()]+=wrhs@w[[0,3]]
X=np.zeros_like(rhs)
for i in range(0,len(w.T),12):X[free,i:i+12]=lu.solve(rhs[free,i:i+12])
del lu
ub=np.einsum('ij,ijk->ik',n,X[nodes])
interp=np.max(abs(ub-H@F-M@w[[0,3]]))
print('output interpolation',interp)
assert interp<1e-9
uncorrected=np.max(abs(K[free]@X-rhs[free]))
reaction=np.max(abs(B.T@(K[fixed]@X)+w))
balance=np.max(abs(np.vstack([rigid(t)for t in P]).T@rhs[nodes.ravel()]-w))
print('force check',uncorrected,reaction,balance)
assert max(uncorrected,reaction,balance)<1.e-5
bb=sk.Basis(m,b.elem,quadrature=(np.full((3,1),.25),np.array([1/6.])))
S=[]
for x in X.T:
 G=bb.interpolate(x).grad[:,:,:,0]
 stress=mu*(G+G.swapaxes(0,1))+lam*np.eye(3)[:,:,None]*G.trace()
 S.append(stress[[0,1,2,0,0,1],[0,1,2,1,2,2]])
def vm(ss):
 a,b,c,d,e,g=ss
 return np.sqrt(.5*((a-b)**2+(a-c)**2+(b-c)**2)+3*(d*d+e*e+g*g))
Y=vm(np.array(S).transpose(1,2,0));Y0=vm((r['M']@w).transpose(1,0,2))
V=bb.dx[:,0];rho=np.linalg.norm(C[:,1:],axis=1)
inside=(rho<10.5)&(abs(C[:,0]-89)<8.5)
shoulder=np.linalg.norm(C[:,:2]-[81.55,14.4],axis=1)<2.5
zones={'bore':inside,'R35':shoulder,'eye':C[:,1]<17,'farEye':(~inside)&(C[:,1]<17),'R5':np.linalg.norm(C[:,:2]-[82.5,24],axis=1)<3.,'fork':C[:,1]>=44,'whole':np.ones(len(C),bool)}
rows=[]
for i,r0 in enumerate(contacts):
 for name,ind in zones.items():
  sel=np.flatnonzero(ind);v=V[ind]
  vals={}
  for prefix,y in [('old',Y0),('new',Y)]:
   s=y[ind,i];idx=np.argsort(s)
   vals.update({prefix+'Peak':max(s),prefix+'P99':s[idx[np.searchsorted(np.cumsum(v[idx]),sum(v)*.99)]],prefix+'V100':sum(v[s>=100])})
  uid=sel[Y[sel,i].argmax()]
  rows.append(dict(column=i,zone=name,**r0,**vals,x=C[uid,0],y=C[uid,1],z=C[uid,2]))
save('stress',rows)
np.savez_compressed('fields.npz',C=C,V=V,Y=Y,old=Y0,ub=ub)
for zone in zones:
 print(zone,max((float(t['newPeak']),t['column'])for t in rows if t['zone']==zone))

