import numpy as np,gmsh,csv
from skfem import *
G=gmsh.model.geo
def mesh(R,h,L):
 gmsh.initialize()
 gmsh.option.setNumber('General.Terminal',0)
 gmsh.model.add("notch")
 def pt(x,y,H=.5):return G.addPoint(x,y,0,H)
 A=pt(4,-L);B=pt(7,-L);C=pt(7,L);D=pt(4,L)
 path=[G.addLine(A,B)]
 if R:
  lo,hi=-.695,.695
  l=pt(7,lo,.09);m=pt(6.5+R,lo,h);n=pt(6.5,lo+R,h)
  p=pt(6.5,hi-R,h);q=pt(6.5+R,hi,h);r=pt(7,hi,.09)
  path.extend([G.addLine(B,l),G.addLine(l,m),G.addCircleArc(m,pt(6.5+R,lo+R),n),G.addLine(n,p),G.addCircleArc(p,pt(6.5+R,hi-R),q),G.addLine(q,r),G.addLine(r,C)])
 else:path.append(G.addLine(B,C))
 path.extend([G.addLine(C,D),G.addLine(D,A)])
 G.addPlaneSurface([G.addCurveLoop(path)]);G.synchronize()
 gmsh.model.mesh.generate(2)
 ids,xyz,_=gmsh.model.mesh.getNodes()
 tri=gmsh.model.mesh.getElementsByType(2)[1]
 inv=np.zeros(max(ids)+1,dtype=int);inv[ids]=np.arange(len(ids))
 m=MeshTri(xyz.reshape(-1,3)[:,:2].T.copy(),inv[tri].reshape(-1,3).T.copy()).remove_unused_nodes()
 gmsh.finalize()
 return m
nu=.3;E=210000.;G0=E/2/(1+nu);la=2*G0*nu/(1-2*nu)
I=np.pi/4*(7**4-4**4);M=1000.
def strain(u,r):
 p=(u[0]+u[1])/r;g=u.grad
 return np.array([g[0,0],p,g[2,1],g[1,0]-p,g[1,1]-u[2]/r,g[0,1]+g[2,0]])
def stress(e):
 s=e*G0;s[:3]=2*s[:3]+la*e[:3].sum(0)
 return s
@BilinearForm
def form(u,v,w):
 r=w.x[0];return r*np.sum(stress(strain(u,r))*strain(v,r),axis=0)
@LinearForm
def rhs(v,w):
 r,z=w.x;return r*(M*r/I)*np.sign(z)*v[2]
def run(R,h,L):
 m=mesh(R,h,L)
 e=ElementVector(ElementTriP2(),dim=3)
 b=Basis(m,e,intorder=4)
 fac=FacetBasis(m,e,facets=m.facets_satisfying(lambda x:np.isclose(abs(x[1]),L)))
 K=asm(form,b);f=asm(rhs,fac)
 x=np.argmin(np.linalg.norm(m.p-np.array([[4],[0]]),axis=0))
 U=solve(*condense(K,f,D=b.nodal_dofs[[0,2],x]))
 r,z=b.global_coordinates()
 s=stress(strain(b.interpolate(U),r))
 mask=np.abs(z)<1.
 v=np.sqrt(((s[:3]-np.roll(s[:3],1,axis=0))**2).sum(0)*.5+3*s[-1]**2)
 w=np.sqrt(3*(s[3]**2+s[4]**2));vmax=np.maximum(v,w)
 j=np.unravel_index(np.argmax(vmax*mask),r.shape)
 rad=6.5 if R else 7
 nom=M*rad/(np.pi/4*(rad**4-4**4))
 return dict(radius=R,target_step=h,L=L,dof=b.N,peak_r=r[j],peak_z=z[j],peak_vm=vmax[j],peak_zz=s[2][mask].max(),vmK=vmax[j]/nom,zzK=s[2][mask].max()/nom,work=np.pi*f@U)
with open('kt8.csv','w',newline='')as fp:
 for i,(R,h,L) in enumerate([(0,.08,14),(.18,.04,14),(.18,.02,14),(.18,.01,14),(.18,.01,22),(.08,.01,14),(.24,.01,14),(.18,.005,14)]):
  r=run(R,h,L)
  if not i:out=csv.DictWriter(fp,fieldnames=r);out.writeheader()
  out.writerow(r);fp.flush();print(r,flush=True)

