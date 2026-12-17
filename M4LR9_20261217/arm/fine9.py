import numpy as np, gmsh, skfem as sk,time,sys
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import splu
def rigid(p):
 x,y,z=p;return np.c_[np.eye(3),[[0,z,-y],[-z,0,x],[y,-x,0]]]
def run(q,h):
 t0=time.time()
 j=q[-2];i=int(q[-1]);a=np.deg2rad(60 if j=='C' else 65)
 u=np.array([np.cos(a),np.sin(a),0.]);o=np.array([89. if i==2 else 73.,0,0])
 gmsh.initialize();g=gmsh.model;gmsh.option.setNumber('General.Terminal',0)
 g.occ.importShapes(q+'.step');g.occ.synchronize()
 for n,v in [('Mesh.MeshSizeMax',h),('Mesh.MeshSizeMin',.65*h),('Mesh.MinimumCirclePoints',12),('Mesh.Algorithm',5),('General.NumThreads',1)]:gmsh.option.setNumber(n,v)
 # Distance-controlled size at inside fork shoulder, L09 sensitivity at the new fillet and outer mid-arm corner
 L=np.array([.5,.8660254037844386,0]);K0=np.array([.8660254037844386,-.5,0])
 P=L*87.4+K0*16.0
 gmsh.option.setNumber('Mesh.MeshSizeMin',.50)
 def size(d,t,x,y,z,r):
  return min(h,.62+.52*max(0,np.hypot(x-P[0],y-P[1])-1.8),.62+.52*max(0,np.hypot(x-82,y-12)-1.5),.50+.58*max(0,np.hypot(x-81.55,y-14.4)-1.65),.55+.6*max(0,np.hypot(x-82.5,y-24)-1.35))
 g.mesh.setSizeCallback(size)
 gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary',0)
 g.mesh.generate(3)
 g.mesh.removeSizeCallback()
 tags,p,_=g.mesh.getNodes();_,t=g.mesh.getElementsByType(4)
 lookup=np.zeros(int(tags.max())+1,dtype=int);lookup[tags]=np.arange(len(tags))
 m=sk.MeshTet(p.reshape(-1,3).T.copy(),lookup[t].reshape(-1,4).T.copy())
 gmsh.finalize()
 b=sk.Basis(m,sk.ElementVector(sk.ElementTetP2()),intorder=2)
 pts=m.p.T
 def surface(mask):
  f=m.boundary_facets();f=f[mask[m.facets[:,f]].all(0)]
  return b.get_dofs(facets=f).all()
 s0=90.4 if j=='C' else 94.
 d=np.linalg.norm(np.cross(pts,u),axis=1);l=pts@u
 fixed=np.union1d(*[surface((abs(d-6)<1e-4)&(abs(l-s)<3.0001))for s in [s0,s0+20]])
 eye=surface((abs(np.linalg.norm(pts[:,1:],axis=1)-9)<1e-4)&(abs(pts[:,0]-o[0])<7.0001))
 dof=np.r_[fixed,eye];free=np.setdiff1d(np.arange(b.N),dof)
 print(q,h,b.N,m.nelements,len(fixed),len(eye),flush=True)
 assert len(eye)>150 and len(fixed)>150
 assert np.unique(dof).size==len(dof)
 B=np.vstack([rigid(b.doflocs[:,k]-o)for k in eye[::3]])
 lam,mu=lame_parameters(69000.,.33)
 K=sk.asm(linear_elasticity(lam,mu),b).tocsc()
 F=K[free,:][:,eye]@B
 lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A');W=lu.solve(F);del lu
 S=B.T@(K[eye,:][:,eye]@B)-F.T@W
 H=np.linalg.inv((S+S.T)*.5)
 assert np.linalg.eigvalsh(H).min()>0
 X=np.zeros((b.N,6));X[free]=-W@H;X[eye]=B@H
 R=K@X;res=np.max(abs(B.T@R[eye]-np.eye(6)))
 Z=np.vstack([rigid(b.doflocs[:,k]-o)for k in fixed[::3]])
 res2=np.max(abs(Z.T@R[fixed]+np.eye(6)))
 assert max(res,res2)<1e-5
 del K
 bb=sk.Basis(m,b.elem,quadrature=(np.full((3,1),.25),np.array([1/6.])))
 C=m.p[:,m.t].mean(1).T;V=bb.dx[:,0]
 A=[]
 for k in range(6):
  G=bb.interpolate(X[:,k]).grad[:,:,:,0]
  stress=mu*(G+G.swapaxes(0,1))+lam*np.eye(3)[:,:,None]*G.trace()
  A.append(stress[[0,1,2,0,0,1],[0,1,2,1,2,2]])
 M=np.array(A).T
 print(q,h,res,res2,H.diagonal(),V.sum(),time.time()-t0,flush=True)
 np.savez_compressed('fine'+q+'_%g.npz'%h,H=H,ndof=b.N,C=C,V=V,M=M,u=u,o=o,res=res,res2=res2,fixed=len(fixed),eye=len(eye))
for q in sys.argv[2:]:run(q,float(sys.argv[1]))




