from src import *
s=k8('pin/offset8.py')
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub('def run(sign,kw,r,l,h,ki,ks,ky,dy):','def run(sign,kw,r,l,h,ki,ks,ky,dy,bpin,dual,shear):')
sub(' def eval0(x,full=False):',''' # opposite tongue in place when dual. E, G for steel pin assumed.
 if dual:
  D=np.concatenate((D,D[:,2:3]),1);D[:,-1,2]*=-1
  K=np.c_[K,K[:,2]];bias=np.c_[bias,bias[:,2]];H=np.c_[H,H[:,2]]
 if bpin:
  a0=r-bpin;I=np.pi*3**4/64;Ep=200000.;Gp=Ep/2.6
  CC=a0**2*np.array([[a0+2*bpin,bpin],[bpin,a0+2*bpin]])/(3*Ep*I)
  if shear:CC+=(a0*np.eye(2)+a0**2/(2*bpin)*np.array([[1,-1],[-1,1]]))/(.9*Gp*np.pi*2.25)
  Winv=np.kron(np.linalg.inv(CC),np.eye(2))
  B=np.c_[B,-np.eye(4)]
  D=np.pad(D,((0,0),(0,0),(0,4)))
  y=np.pad(y,((0,0),(0,4)))
 def eval0(x,full=False):''')
sub('  if not full:return E','  if bpin:E+=.5*np.sum((x[:,6:]@Winv)*x[:,6:],1)\n  if not full:return E')
sub('  for i in [0,1]:','  if bpin:\n   grad[:,6:]+=x[:,6:]@Winv;J[:,6:,6:]+=Winv\n  for i in [0,1]:')
sub(' for it in range(60):',' if bpin:x=np.pad(x,((0,0),(0,4)))\n for it in range(100):')
sub('100.,1.,1.])','100.,1.,1.]+([1.]*4 if bpin else []))')
sub(' return dict(ky=', ' return dict(dog2=(f[:,-1] if dual else 0*T),w1=(x[:,6] if bpin else 0*T),w2=(x[:,8] if bpin else 0*T),t1=(x[:,7] if bpin else 0*T),t2=(x[:,9] if bpin else 0*T),ky=')
Path("beam.py").write_text(s,encoding='utf8')

