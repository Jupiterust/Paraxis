"""Independent strain-to-stress and weak equilibrium check for archived 3D states."""
from audit17 import *
import itertools
def recover(f):
 with np.load(f,allow_pickle=False)as z:
  X,U,F,R,elem,part,fix,V,normal,pair,typ,A,kc,fc,E,nu,ss=[z[k]for k in 'X U F R ele part fix V normal pair type A kc fc E nu sign'.split()]
 assert np.max(abs(X[pair[:,0]]-X[pair[:,1]]))<1e-8
 assert np.max(abs(U[fix]))<1e-10 and np.max(abs(R[~fix]))<1e-6
 dis=np.einsum('bi,bi->b',U[pair[:,0]]-U[pair[:,1]],normal)
 law=abs(fc-kc*A*dis.clip(min=0)).max()
 rhs=F+R
 np.add.at(rhs,pair[:,0],-fc[:,None]*normal)
 np.add.at(rhs,pair[:,1],fc[:,None]*normal)
 total=2*F[:,2].sum()
 assert min(fc)>-1e-7 and total>0
 err=0.
 for tag in (0,1):
  ix=typ==tag
  err=max(err,abs(2*sum(fc[ix])-total),abs(fc[ix]@X[pair[ix,0],0]-F[:,2]@X[:,0]))
 internal=np.zeros_like(X);Q=np.zeros_like(V);Vcalc=Q.copy()
 # stress projection via eigenvalues from 3D strain
 def gradient(pt,x,u):
  local=np.stack([ss[:,i]*np.prod(np.delete(1+ss*pt,i,axis=1),axis=1)/8 for i in range(3)],axis=0)
  jac=local@x
  det=np.linalg.det(jac);assert min(det)>0
  grad=np.linalg.solve(jac,np.broadcast_to(local,(len(x),3,8)))
  j=grad@u
  e=(j+j.swapaxes(1,2))*.5
  s=E/(1+nu)*(e+np.eye(3)*np.trace(e,axis1=1,axis2=2)[:,None,None]*nu/(1-2*nu))
  return det,grad,e,s
 center=[]
 for i in range(0,len(elem),2048):
  sub=slice(i,i+2048);el=elem[sub];x=X[el];u=U[el]
  for pt in itertools.product([1/math.sqrt(3),-1/math.sqrt(3)],repeat=3):
   det,B,e,s=gradient(pt,x,u)
   Q[sub]+=np.sum(e*s,axis=(1,2))*det;Vcalc[sub]+=det
   np.add.at(internal,el,(B.swapaxes(1,2)@s)*det[:,None,None])
  pr=np.linalg.eigvalsh(gradient(np.zeros(3),x,u)[3])
  center.extend(np.sqrt(np.sum((pr-np.roll(pr,1,axis=1))**2,axis=1)/2))
 res=abs(internal-rhs).max()
 work=abs(np.sum(U*F)-Q.sum()-dis@fc)
 dv=abs(V-Vcalc).max()
 out=dict(file=str(f).replace(chr(92),'/'),n=len(X),cells=len(elem),fullN=total,law=law,eq=err,node=res,work=work,dv=dv,axial_um=2000*(F*U).sum()/total)
 assert max(law,err,res,work,dv)<1e-5
 # Material-axis bands use mean nodal radius, avoid false inclusion near cylindrical boundaries
 rad=np.linalg.norm(X[:,:2],axis=1)[elem].mean(1);zc=X[:,2][elem].mean(1)
 for key,mask in [('toe',(part==0)&(rad<5.18-1e-7)&(zc>4.32)),('ring',part==1),('lip',(part==2)&(rad>4.285+1e-7)&(zc>5.64))]:
  vm=np.array(center)[mask]
  out.update({key+'RMS':np.sqrt(np.average(vm**2,weights=V[mask])),key+'Max':vm.max()})
 for i,key in enumerate(['washer','stop','shaft']):
  m=typ==i
  out[key+'Pressure']=max(fc[m]/A[m])
  out[key+'Pen_um']=1000*max(dis[m])
 return out
if __name__=='__main__':
 rows=[]
 for f in sorted(Path('joint').glob('*.npz')):
  if 'ele' not in np.load(f).files:continue
  rows.append(recover(f));print(f,rows[-1]['node'],rows[-1]['fullN'],flush=True)
 write('hexAudit',rows)
