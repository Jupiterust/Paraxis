import gmsh,skfem as sk,numpy as np
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import spsolve
from solver import wr
from pathlib import Path
def trial(h,Q):
 gmsh.initialize();g=gmsh.model;gmsh.option.setNumber('General.Terminal',0)
 a=g.occ;rect=a.addRectangle(-11,-8,0,22,16)
 a.cut([(2,rect)],[(2,a.addDisk(t,0,0,3.01,3.01))for t in [-5.5,5.5]])
 a.synchronize();gmsh.option.setNumber('Mesh.MeshSizeMax',h);gmsh.option.setNumber('Mesh.MeshSizeMin',h)
 g.mesh.generate(2)
 tags,p,_=g.mesh.getNodes();_,e=g.mesh.getElementsByType(2)
 d=np.zeros(int(tags.max())+1,dtype=int);d[tags]=np.arange(len(tags))
 m=sk.MeshTri(p.reshape(-1,3)[:,:2].T.copy(),d[e].reshape(-1,3).T.copy());gmsh.finalize()
 b=sk.Basis(m,sk.ElementVector(sk.ElementTriP2()),intorder=3)
 lm,mu=lame_parameters(69000,.33);lm=2*mu*lm/(lm+2*mu)
 K=sk.asm(linear_elasticity(lm,mu),b).tocsr()*1.5
 xy=b.doflocs.T[::2]
 edges=m.facets[:,m.boundary_facets()].T
 f=sk.Basis(m,sk.ElementVector(sk.ElementTriP2()),quadrature=(np.array([[0.,1.,0.],[0.,0.,1.]]),np.ones(3)/6))
 X,Y=f.global_coordinates()
 for anchor in ['ends','rim']:
  fixed=(abs(xy[:,1])>7.9999)|((abs(xy[:,0])>10.9999)&(anchor=='rim'))
  free=np.flatnonzero(~np.repeat(fixed,2))
  B=[];pr=[]
  for n in [1,3]:
   F=np.zeros((len(xy),2));peak=0
   for a,q in zip([-5.5,5.5],Q):
    t=edges[(abs(np.linalg.norm(xy[edges]-[a,0],axis=2)-3.01)<1e-5).all(1)]
    mid=xy[t].mean(axis=1)
    normal=mid-[a,0];normal/=np.linalg.norm(normal,axis=1)[:,None]
    # areal pressure on 1.40 mm projected contact, weights corrected to exact vector
    L=np.linalg.norm(xy[t[:,1]]-xy[t[:,0]],axis=1)
    w=np.maximum(normal@q/np.linalg.norm(q),0)**(n-1) if n>1 else np.ones(len(t))
    w*=normal@q>0
    pressure=w*(normal@np.linalg.solve(normal.T@((L*w)[:,None]*normal),q))
    assert min(pressure)>-1e-7
    peak=max(peak,pressure.max()/1.4)
    k=pressure[:,None]*L[:,None]*normal
    assert np.max(abs(k.sum(0)-q))<1e-8
    ids=np.array([m.facets.shape[1]]) # edge nodes from facet dofs
    ids=b.dofs.facet_dofs[0,m.boundary_facets()[(abs(np.linalg.norm(xy[edges]-[a,0],axis=2)-3.01)<1e-5).all(1)]]//2
    assert abs(xy[ids]-mid).max()<1e-8
    for j,c in [(t[:,0],1),(ids,4),(t[:,1],1)]:np.add.at(F,j,c*k/6)
   B.append(F.ravel());pr.append(peak)
  B=np.stack(B,1);U=np.zeros_like(B);U[free]=spsolve(K[free][:,free],B[free])
  assert abs((K@U-B)[free]).max()<1e-6
  for j,n in enumerate([1,3]):
   d=f.interpolate(U[:,j]).grad;tr=d[0,0]+d[1,1]
   x=2*mu*d[0,0]+lm*tr;y=2*mu*d[1,1]+lm*tr;z=mu*(d[1,0]+d[0,1])
   vm=np.sqrt(x*x+y*y-x*y+3*z*z)
   sel=np.hypot(abs(X)-5.5,Y)<4.01
   loc=np.unravel_index(np.where(sel,vm,-1).argmax(),X.shape)
   yield dict(h=h,anchor=anchor,n=n,dof=b.N,p=pr[j],vm=vm[loc],x=X[loc]+72,y=Y[loc])
if __name__=='__main__':
 W=np.load('Rsol.npz')['wall']
 j,i,u,s,k=np.unravel_index(np.linalg.norm(W,axis=4).argmax(),W.shape[:4]+(832,))
 Q=W[j,i,:,s,:,k];print(j,i,u,s,k,Q,flush=True);rows=[]
 for h in [.5,.25,.15]:
  for r in trial(h,Q):rows.append(r);print(r,flush=True)
 wr('hole',rows)

