import numpy as np,gmsh,skfem as sk
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import splu
import sys,json
def rigid(p):
 x,y,z=p;return np.c_[np.eye(3),[[0,z,-y],[-z,0,x],[y,-x,0]]]
def seat(j,h):
 gmsh.initialize();g=gmsh.model;gmsh.option.setNumber('General.Terminal',0)
 g.occ.importShapes('Bseat%d.step'%j);g.occ.synchronize()
 gmsh.option.setNumber('Mesh.MeshSizeMax',h);gmsh.option.setNumber('Mesh.MeshSizeMin',h*.65)
 gmsh.option.setNumber('Mesh.MinimumCirclePoints',10)
 g.mesh.generate(3)
 tags,p,_=g.mesh.getNodes()
 _,t=g.mesh.getElementsByType(4)
 lookup=np.zeros(int(tags.max())+1,dtype=int);lookup[tags]=np.arange(len(tags))
 m=sk.MeshTet(p.reshape(-1,3).T.copy(),lookup[t].reshape(-1,4).T.copy())
 gmsh.finalize()
 b=sk.Basis(m,sk.ElementVector(sk.ElementTetP2()),intorder=2)
 K=sk.asm(linear_elasticity(*lame_parameters(69000.,.33)),b).tocsc()
 pts=b.doflocs.T[::3]
 assert np.max(abs(pts-b.doflocs.T[1::3]))<1e-7
 T=np.array(json.load(open('motors.json'))['L'+str(j)]);y=(T@[0,-41.1,0,1])[1]
 v=np.radians([110,170]);u=np.array([np.cos(v),[0,0],np.sin(v)]).T
 C=np.vstack([(T@[0,-42.1,0,1])[:3],61*u+[0,y,0]])
 a=np.deg2rad(np.arange(30,360,60));holes=np.array([50*np.cos(a),50*np.sin(a)]).T@T[[0,2]][:,[0,2]].T
 r=np.linalg.norm(pts[:,None,::2]-holes,axis=2).min(1)
 print(j,h,b.N,flush=True)
 # all annulus rigid to r54, or six bearing patches only
 for variant in ['ring','pads']:
  ind=[np.where(np.linalg.norm(pts[:,::2],axis=1)<=54.00001 if variant=='ring' else r<3.4)[0]]
  ind.extend(np.where(abs(pts@x-61)<1e-5)[0]for x in u)
  nod=np.concatenate(ind);dof=(3*nod[:,None]+np.arange(3)).ravel()
  free=np.setdiff1d(np.arange(b.N),dof)
  B=np.zeros((len(nod),3,18));start=0
  for i,ix in enumerate(ind):
   B[start:start+len(ix),:,6*i:6*i+6]=[rigid(pts[q]-C[i])for q in ix];start+=len(ix)
  B=B.reshape(-1,18)
  F=K[free,:][:,dof]@B
  lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
  W=lu.solve(F)
  H=B.T@(K[dof,:][:,dof]@B)-F.T@W
  del lu,W
  H=(H+H.T)/2
  D=np.vstack([np.vstack([rigid(x),np.c_[np.zeros((3,3)),np.eye(3)]])for x in C-C[0]])
  e=np.linalg.norm(H@D)/np.linalg.norm(H)
  print(variant,[len(q)for q in ind],e,np.linalg.eigvalsh(H)[6],flush=True)
  assert e<1e-7 and np.linalg.eigvalsh(H)[6]>0
  # strip cancellation error in rigid modes
  Q=np.eye(18)-D@np.linalg.pinv(D)
  np.savez('Bseat%d_%g_%s.npz'%(j,h,variant),H=Q@H@Q,C=C,ndof=b.N,res=e)
if __name__=='__main__':
 for h in [float(z)for z in sys.argv[1:]]:
  for j in range(1,5):seat(j,h)
