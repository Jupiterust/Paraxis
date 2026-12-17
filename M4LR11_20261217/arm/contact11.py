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
 g.occ.importShapes('E:/Paraxis/M4LR10_20261217/arm/'+q+'.step');g.occ.synchronize()
 for n,v in [('Mesh.MeshSizeMax',h),('Mesh.MeshSizeMin',.65*h),('Mesh.MinimumCirclePoints',12),('Mesh.Algorithm',5),('General.NumThreads',1)]:gmsh.option.setNumber(n,v)
 g.mesh.generate(3)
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

 # quadratic triangle consistent nodal loads for uniform pressure: 3 edge midpoints, no vertex
 facets=m.boundary_facets()
 mask=(abs(np.linalg.norm(pts[:,1:],axis=1)-9)<1e-4)&(abs(pts[:,0]-o[0])<7.0001)
 facets=facets[mask[m.facets[:,facets]].all(0)]
 edges=np.asarray(m.f2e[:,facets])
 face=m.facets[:,facets]
 a0,b0,c0=[pts[u]for u in face]
 tri=np.linalg.norm(np.cross(b0-a0,c0-a0),axis=1)/2.
 weights=np.bincount(edges.ravel(),np.tile(tri/3,3))
 ids=np.nonzero(weights)[0]
 nodes=b.edge_dofs[:,ids].T
 q0=b.doflocs[:,nodes[:,0]].T-o
 n=q0.copy();n[:,0]=0;n/=np.linalg.norm(n,axis=1)[:,None]
 area=weights[ids]
 eyeMask=np.isin(nodes,eye)
 assert eyeMask.all() and np.unique(nodes).size==nodes.size
 A=area*7/9
 D=np.c_[n[:,1:],np.cross(q0,n)[:,1:]]
 print('ndof,contacts,area,h',b.N,len(ids),sum(A),h,flush=True)
 lam,mu=lame_parameters(69000.,.33)
 K=sk.asm(linear_elasticity(lam,mu),b).tocsc()
 free=np.setdiff1d(np.arange(b.N),fixed)
 lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
 print('LU ready',time.time()-t0,flush=True)
 def solve(rhs):
  X=np.zeros_like(rhs);X[free]=lu.solve(rhs[free]);return X
 rho=np.zeros_like(n);rho[:,0]=1
 tau=np.cross(rho,q0)
 axial=np.vstack([rho[j] for j in range(len(ids))])
 # balanced axial + torsional basis with zero induced bending
 axbase=np.c_[np.ones(len(ids)),q0[:,2],-q0[:,1]]
 share=A*(axbase@np.linalg.solve(axbase.T@(A[:,None]*axbase),[1.,0,0]))
 wrhs=np.zeros((b.N,2))
 wrhs[nodes,0]=axial*share[:,None]
 twist=A/((tau**2).sum(1)@A)
 wrhs[nodes,1]=tau*twist[:,None]
 allB=np.vstack([rigid(t)for t in q0])
 tor=allB.T@wrhs[nodes.ravel()]
 print('axial and torsion',tor,flush=True)
 wrhs[nodes.ravel(),1]+=allB@np.linalg.solve(allB.T@allB,np.eye(6)[:,3]-tor[:,1])
 assert abs(allB.T@wrhs[nodes.ravel()]-np.eye(6)[:,[0,3]]).max()<1e-10
 def pressure(rhs):
  load=np.zeros((b.N,rhs.shape[1]));load[nodes]=n[:,:,None]*rhs[:,None,:];return load
 def disp(state):
  return np.einsum('ij,ijk->ik',n,state[nodes])
 influence=np.zeros((len(A),len(A)))
 for i in range(0,len(A),12):
  j=min(i+12,len(A))
  X=solve(pressure(np.eye(len(A))[:,i:j]))
  influence[:,i:j]=disp(X)
  if i%120==0:print('col',i,time.time()-t0,flush=True)
 M=disp(solve(wrhs))
 assert np.max(abs(influence-influence.T))<1e-9
 print('complete',time.time()-t0,flush=True)
 np.savez_compressed('normal.npz',H=(influence+influence.T)/2,M=M,P=q0,D=D,A=A,n=n)
 np.savez_compressed('mesh.npz',points=m.p,t=m.t,fixed=fixed,nodes=nodes,wrhs=wrhs[nodes.ravel()])
run("RC2",2.4)
