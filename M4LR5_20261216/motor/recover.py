from solver import *
import gmsh,skfem as sk
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import splu
T=json.load(open('E:/Paraxis/M4L_20261216/motors.json'))
def bolt(r,ang,y):
 a=np.deg2rad(np.arange(0,360,60)+ang)
 return np.array([r*np.cos(a),np.full(6,y),r*np.sin(a)]).T
cp=bolt(53,0,-34.1)
anchor=bolt(50,30,-40.1)
M=np.vstack([shift(p-[0,-42.1,0])[:3]for p in cp])
F=np.hstack([np.kron(np.eye(2),np.array(T[n])[:3,:3].T)@loads[i*6:i*6+6] for i,n in enumerate(mot)])
fb=M@np.linalg.solve(M.T@M,F)
assert abs(M.T@fb-F).max()<1e-7
print('bolt',abs(fb).max(),flush=True)
def run(name,h):
 gmsh.initialize();g=gmsh.model;gmsh.option.setNumber('General.Terminal',0)
 g.occ.importShapes('E:/Paraxis/M4LR4_20261216/motor/mesh'+name+'.step');g.occ.synchronize()
 for k,o in [('MeshSizeMax',h),('MeshSizeMin',.15*h),('MinimumCirclePoints',12),('Algorithm',6)]:gmsh.option.setNumber('Mesh.'+k,o)
 g.mesh.generate(3)
 tags,p,_=g.mesh.getNodes()
 _,t=g.mesh.getElementsByType(4)
 lookup=np.zeros(int(tags.max())+1,dtype=int);lookup[tags]=np.arange(len(tags))
 pt=p.reshape(-1,3)
 m=sk.MeshTet(pt.T.copy(),lookup[t].reshape(-1,4).T.copy())
 gmsh.finalize()
 b=sk.Basis(m,sk.ElementVector(sk.ElementTetP1()))
 K=sk.asm(linear_elasticity(*lame_parameters(69000.,.33)),b).tocsc()
 def patch(c,r):
  ix=np.where((abs(pt[:,1]-c[1])<1e-5)&(np.linalg.norm(pt-c,axis=1)<r))[0];assert len(ix)>5
  return ix
 dof=lambda i:(3*i[:,None]+np.arange(3)).ravel()
 bd=dof(np.concatenate([patch(c,3.51)for c in anchor]))
 free=np.setdiff1d(np.arange(b.N),bd)
 W=np.zeros((b.N,6))
 for j,c in enumerate(cp):
  i=patch(c,3.46);a=np.vstack([shift(p-c)[:3]for p in pt[i]])
  w=a@np.linalg.pinv(a.T@a)[:,:3]
  assert abs((a.T@w)-np.eye(6)[:,:3]).max()<1e-8
  W[dof(i)]=w@M[3*j:3*j+3]@np.linalg.inv(M.T@M)
 print(name,h,b.N,'free',len(free),flush=True)
 lu=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
 u=lu.solve(W[free]);err=abs(K[free,:][:,free]@u-W[free]).max()
 H=W[free].T@u
 assert err<1e-9 and abs(H-H.T).max()<1e-12 and np.linalg.eigvalsh(H)[0]>0
 store[name]=(H+H.T)/2
 d=H@F;R=np.linalg.norm(d[3:],axis=0)*180/np.pi;U=np.linalg.norm(d[:3],axis=0);E=(d*F).sum(0)
 return dict(name=name,h=h,n=b.N,U=U.max(),R=R.max(),work=E.max(),motor=mot[E.argmax()//832],case=E.argmax()%832,res=err)

if __name__=='__main__':
 out=[]
 for h in [3.2,2.2]:
  store={}
  for n in ['stock','P3']:
   out.append(run(n,h));print(out[-1],flush=True);wr('recover',out)
  np.savez('H'+str(h)+'.npz',**store)
  for key,v in store.items():np.savetxt('H'+str(h)+'_'+key+'.csv',v,delimiter=',')
