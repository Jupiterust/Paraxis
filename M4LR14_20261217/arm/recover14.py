# Adapted from R12 recover12.py. One R5 factorization for all three grids.
from contact14 import *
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
lam,mu=lame_parameters(69000.,.33)
K=sk.asm(linear_elasticity(lam,mu),b).tocsc()
lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
maps=[np.load('raw%d.npz'%j)for j in (24,32,40)]
w,F=[np.vstack([x[key]for x in maps]).T for key in ('w','fo')]
contacts=[x for j in (24,32,40) for x in read('contact%d.csv'%j)]
bb=sk.Basis(m,b.elem,quadrature=(np.full((3,1),.25),np.array([1/6.])))
def vm(ss):
 a,b,c,d,e,g=ss
 return np.sqrt(.5*((a-b)**2+(a-c)**2+(b-c)**2)+3*(d*d+e*e+g*g))
Y=np.empty((len(C),len(contacts)))
ub=np.empty_like(F)
interp=uncorrected=reaction=balance=0.
R=np.vstack([rigid(t)for t in P]).T
Kf=K[free];Kc=K[fixed]
del K
for i in range(0,len(contacts),12):
 sl=slice(i,i+12)
 ww=w[:,sl];ff=F[:,sl]
 rhs=np.zeros((b.N,ww.shape[1]))
 rhs[nodes]=n[:,:,None]*ff[:,None,:]
 rhs[nodes.ravel()]+=wrhs@ww[[0,3]]
 X=np.zeros_like(rhs)
 X[free]=lu.solve(rhs[free])
 ub[:,sl]=np.einsum('ij,ijk->ik',n,X[nodes])
 interp=max(interp,np.max(abs(ub[:,sl]-H@ff-M@ww[[0,3]])))
 uncorrected=max(uncorrected,np.max(abs(Kf@X-rhs[free])))
 reaction=max(reaction,np.max(abs(B.T@(Kc@X)+ww)))
 balance=max(balance,np.max(abs(R@rhs[nodes.ravel()]-ww)))
 for j,x in enumerate(X.T):
  G=bb.interpolate(x).grad[:,:,:,0]
  stress=mu*(G+G.swapaxes(0,1))+lam*np.eye(3)[:,:,None]*G.trace()
  Y[:,i+j]=vm(stress[[0,1,2,0,0,1],[0,1,2,1,2,2]])
 if i%120==0:log('recovered',i+ww.shape[1])
del lu
print('output interpolation',interp)
assert interp<1e-9
print('force check',uncorrected,reaction,balance)
assert max(uncorrected,reaction,balance)<1.e-5
V=bb.dx[:,0];rho=np.linalg.norm(C[:,1:],axis=1)
inside=(rho<10.5)&(abs(C[:,0]-89)<8.5)
shoulder=np.linalg.norm(C[:,:2]-[81.55,14.4],axis=1)<2.5
zones={'bore':inside,'R35':shoulder,'eye':C[:,1]<17,'farEye':(~inside)&(C[:,1]<17),'R5':np.linalg.norm(C[:,:2]-[82.5,24],axis=1)<3.,'fork':C[:,1]>=44,'whole':np.ones(len(C),bool)}

rows=[]
prevstress={(int(t["grid"]),int(t["i"]),t["zone"]):float(t["newPeak"])for t in read(old/"stress.csv")}
for i,r0 in enumerate(contacts):
 row=dict(column=i,**r0)
 for name,ind in zones.items():
  sel=np.flatnonzero(ind)
  v=V[ind]
  s=Y[ind,i]
  idx=np.argsort(s)
  row[name]=max(s)
  row[name+'P99']=s[idx[np.searchsorted(np.cumsum(v[idx]),np.sum(v)*.99)]]
  if name=='bore':
   row['boreV100']=np.sum(v[s>=100])
   row['x'],row['y'],row['z']=C[sel[s.argmax()]]
  if r0['replay']:
   nt,j=int(r0["grid"]),int(r0["idx"])
   assert abs(max(s)-prevstress[nt,j*8+2 if nt==32 else j,name])<1e-7
 rows.append(row)
save('stress',rows)
keep=[i for i,r in enumerate(rows) if int(r['idx']) in (3,12)]
np.savez_compressed('fields.npz',C=C,V=V,columns=keep,Y=Y[:,keep],ub=ub)
for zone in zones:
 print(zone,max((t[zone],t['column'])for t in rows))
