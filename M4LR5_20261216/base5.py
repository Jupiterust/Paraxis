from solver import *
from calc3 import stepbeam
from scipy.linalg import block_diag
root=Path('E:/Paraxis')
bb=root/'M4LR2_20261216';cc=root/'M4LR3_20261216';d=root/'M4LR4_20261216'
def support(reinforce,h=1.85,kn=1e5,kt=1e4,beam=1,fix=False):
 tag='I'; t=1.5
 seats=[np.load(str(Path('V') if k[1] in reinforce else cc/'D' if k[1] in '23' else bb/('C' if k[1]=='1' else 'H'))+'seat'+k[1]+'_%g_pads.npz'%h)for k in mot]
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

 U0=np.zeros((N,48))
 U0[free]=np.linalg.solve(K[np.ix_(free,free)],np.eye(N,48)[free])
 assert np.max(abs(K[free]@U0-np.eye(N,48)[free]))<1e-6
 E=np.stack([(H@(B@U0))[6:] for B,H in V]).reshape(8,2,2,2,3,48)
 E=np.einsum('ijk,aibckl->aibcjl',rot,E)
 return U0[:48],E,nodes,K,U0

