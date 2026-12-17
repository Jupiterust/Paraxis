from solver import *
def stepbeam(l,b,thick):
 t=.8;d=22;w=26 if thick else 24.6;u0=1.5 if thick else .8
 # beam coordinates y-world, transverse tangent, radial
 E=69000.;G=E/2.66
 A=d*w-(d-2*t)*(w-2*u0)
 J=2*(d-t)**2*(w-u0)**2/((d-t)/u0+(w-u0)/t)
 K=np.zeros((12,12))
 for j,a in [(0,E*A),(3,G*J)]:
  v=np.zeros(12);v[j]=1;v[j+6]=-1;K+=np.outer(v,v)*a/l
 for j,m,s,breadth,depth in [(1,5,1,d,w),(2,4,-1,w,d)]:
  tb,td=(t,u0) if j==1 else (u0,t)
  I=(breadth*depth**3-(breadth-2*tb)*(depth-2*td)**3)/12
  v=np.zeros(12);v[[j,m,j+6,m+6]]=[1,s*l/2,-1,s*l/2]
  u=np.zeros(12);u[m]=1;u[m+6]=-1
  K+=12*E*I/(l**3*(1+12*E*I/(G*2*tb*(depth-td)*l*l)))*np.outer(v,v)+E*I/l*np.outer(u,u)
 T=np.kron(np.eye(4),[[0,1,0],[-np.sin(b),0,np.cos(b)],[np.cos(b),0,np.sin(b)]])
 return T.T@K@T,A

def calc(tag,h,kn,kt,beam,fix):
 t={'S':.8,'T':1.,'U':.9,'I':1.5}[tag]
 seats=[np.load((Path('.')/'D' if k[-1] in '23' else Path('E:/Paraxis/M4LR2_20261216')/('C' if k[-1]=='1' else 'H')).as_posix()+'seat'+k[-1]+'_%g_pads.npz'%h)for k in mot]
 Y=[p['C'][1,1]+(250 if k[0]=='R' else 0)for k,p in zip(mot,seats)]
 y=np.sort([0]+Y)
 zones=[(v-8,v+8)for v in Y]+[(v-6,v+6)for v in (-88,88)]
 if tag=='I':y=np.unique(np.round(np.r_[y,np.ravel(zones)],6))
 nodes=np.vstack([P]+[np.array([[0,s,0]for s in y])+a*72 for a in directions])
 N=len(nodes)*6
 K=np.zeros((N,N));F=np.zeros((N,832));F[:48]=loads
 def ix(j):return slice(j*6,j*6+6)
 def idx(b,s):return 8+len(y)*b+int(abs(y-s).argmin())
 U=np.vstack([shift(x)for x in nodes])
 V=[];blocks=[]
 ny=np.array([0,1.,0])
 rot=np.array([[n,ny,np.cross(n,ny)]for n in directions])
 for j,p in enumerate(seats):
  c=p['C'].copy()
  if j>=4:c[:,1]+=250
  assert np.max(abs(P[j]-c[0]))<1e-6
  B=np.zeros((30,N));B[:6,ix(j)]=np.eye(6)
  a=[*range(6)];Q=np.zeros((30,30))
  for m in range(8):
   i=m//4;q=idx(i,Y[j]);sl=slice(6+3*m,9+3*m)
   B[sl,ix(q)]=shift(c[m+1]-nodes[q])[:3]
   a+=list(range(6*m+6,6*m+9))
   Q[sl,sl]=rot[i].T@np.diag([1/kn,1/kn,1/kt])@rot[i]
  b=np.setdiff1d(np.arange(54),a)
  H=p['H'];L=H[np.ix_(a,b)]
  H=H[np.ix_(a,a)]-L@np.linalg.solve(H[np.ix_(b,b)],L.T)
  w,T=np.linalg.eigh(H);assert w[6]>0 and abs(w[:6]).max()<1e-4
  T=T[:,6:];H=T@np.linalg.solve(np.diag(1/w[6:])+T.T@Q@T,T.T)
  K+=B.T@H@B;V.append((B,H))
 for i,b in enumerate(args):
  for a,e in zip(y,y[1:]):
   j=idx(i,a);k=idx(i,e);sl=slice(6*j,6*k+6)
   M,A=stepbeam(e-a,b,any(lo<(a+e)/2<hi for lo,hi in zones)) if tag=="I" else mech(e-a,b,t,26,22);M*=beam;K[sl,sl]+=M;blocks.append((M,sl))
 assert np.max(abs(K@U))<.001
 pins=[idx(i,0)for i in range(2)]if not fix else [idx(i,s)for i in range(2)for s in [-111.1,111.1]]
 free=np.setdiff1d(np.arange(N),[6*p+q for p in pins for q in range(6)])
 D=np.zeros_like(F)
 D[free]=np.linalg.solve(K[np.ix_(free,free)],F[free])
 R=K@D-F
 err=np.max(abs(R[free]));bal=np.max(abs(U.T@(R+F)))
 assert err<1e-4 and bal<.001
 def mag(x):return np.linalg.norm(x,axis=0)
 dis=np.array([mag(D[ix(i)][:3])for i in range(8)])
 ang=np.array([mag(D[ix(i)][3:])*180/np.pi for i in range(8)])
 pair=[];hip=[];phi=[]
 for j in (0,2,4,6):
  b=D[ix(j+1)]-shift(P[j+1]-P[j])@D[ix(j)]
  pair.append(mag(b[:3]))
  hip.append(mag((shift([0,125 if j>=4 else -125,0]-P[j+1])@b)[:3]))
  phi.append(mag(b[3:])*180/np.pi)
 total=(D*F).sum(0);E=sum(((M@D[sl])*D[sl]).sum(0)for M,sl in blocks)
 comp=[H@B@D for B,H in V]
 assert max(np.max(abs(z[:6]-loads[ix(j)]))for j,z in enumerate(comp))<1e-4
 raw=np.array([z[6:] for z in comp]).reshape(8,2,2,2,3,-1)
 ear=np.einsum('ijk,aibckl->aibcjl',rot,raw)
 flag=np.array([[m[-1]=='3' or m[-1]=='2' and i==1 for i in range(2)]for m in mot])[:,:,None,None,None]
 e=np.where(flag,14.25,14.65)
 th=np.where(flag,1.5,t)
 b=13-(th+.10)/2
 wall=ear[:,:,:,:,:2,:]
 wall=wall.mean(axis=3,keepdims=True)+(wall-wall.mean(axis=3,keepdims=True))*(e/b)[...,None]
 norm=lambda w:np.linalg.norm(w,axis=4)
 stress=norm(ear[:,:,:,:,:2,:])*(e-b)/(math.pi*(4.5**4-np.where(flag,2,3)**4)/(32*4.5))
 vals=dict(wall_N=norm(wall),wall_MPa=norm(wall)/6/(th-.1),edge_MPa=abs(wall[:,:,:,:,0])/(4.98*(th-.1)),bend_MPa=stress,T_N=abs(ear[:,:,:,:,2]),ear_MPa=norm(ear[:,:,:,:,:2,:])/4.5/np.where(flag,2.2,3))
 key=dict(tag=tag,h=h,kn=kn,kt=kt,beam=beam,fixture=fix)
 rows=[]
 for l,r in [(0,768),(768,800),(800,832)]:
  j,k=np.unravel_index(dis[:,l:r].argmax(),(8,r-l));k+=l
  rows.append(dict(**key,group=l,id=k,motor=mot[j],disp=dis[j,k],angle=ang[:,l:r].max(),rel=np.max(np.array(pair)[:,l:r]),hip=np.max(np.array(hip)[:,l:r]),phi=np.max(np.array(phi)[:,l:r]),beamUE=E[k]/total[k],**{name:z[...,l:r].max() for name,z in vals.items()},err=err,bal=bal))
 if (h,kn,kt,beam,fix)==(1.85,1e5,1e4,1,0):
  np.savez_compressed(tag+'sol.npz',nodes=nodes,D=D,R=R,F=F,K=K,ear=ear,wall=wall,beam=E)
  wr(tag+'station',[dict(motor=mot[j],deg=110+i*60,**{name:x[j,i].max()for name,x in vals.items()},wall_id=vals['wall_N'][j,i].max(axis=(0,1)).argmax()) for j in range(8) for i in range(2)])
 return rows
if __name__=='__main__':
 rows=[]
 for tag in 'STUI':
  for h,kn,kt,beam,fix in [(2.5,1e5,1e4,1,0),(1.85,1e5,1e4,1,0),(1.85,1e5,1,1,0),(1.85,1e4,1e3,1,0),(1.85,1e5,1e4,.7,0),(1.85,1e5,1e4,1,1)]:
   r=calc(tag,h,kn,kt,beam,fix);rows+=r
   print(tag,h,kn,kt,beam,fix,*[round(r[0][k],4)for k in ['disp','angle','rel','hip','phi','beamUE','wall_MPa','bend_MPa','T_N']])
 wr('compare',rows)
