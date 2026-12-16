from pathlib import Path
root9=Path('E:/Paraxis/M4K2R8_20261216')
from core9 import *
from scipy.optimize import root
from pilots8 import flex,x,EI,ro,ri,t,ang,solve
cfg=readcsv(root9/'shoulder/full.csv')
codes=sorted(set(int(max([r for r in cfg if r['tag']==tag and r['group']==grp and int(r['sign'])==sign],key=lambda a:float(a['P']))['idx']) for tag in ['single','opposite','nom'] for grp in ['foot','challenge','Q1','450'] for sign in [1,-1]) | {1312,1313,1232,707,741,749})
at=x<27.6;b=.05*sum((28.5-x[at])/EI[at]);c=.05*sum(1/EI[at]);kn=69000/(.05*sum(1/(np.pi*(ro**2-ri**2))[at]))
rho=1.7396;kc=5e5/(4*rho);kb=30000;km=1/(1/kc+1/kn);joint=km+kb;kr=5e5/(1+5e5*c);beta=b*kr
ks=1/(flex-beta*b+1/20000)
phi=np.radians(np.arange(10,360,40))
pos=np.array([np.cos(phi),0*phi,np.sin(phi)]).T*32
G=np.vstack([np.tile(np.eye(3),9),np.hstack([np.cross(v,np.eye(3)).T/32 for v in pos])])
def modes(a):return np.c_[np.cos(2*a),np.sin(2*a),np.cos(3*a)]
B9=modes(phi);B6=modes(ang)
A6=np.c_[np.ones(6),np.cos(ang),np.sin(ang)]
bins=(np.sqrt(3.44**2+(16-3.44**2)*(np.arange(4)+.5)/4)[:,None,None]*np.c_[np.cos(np.arange(64)*np.pi/32),np.sin(np.arange(64)*np.pi/32)]).reshape(-1,2)
D=np.zeros((27,3));D[1::3]=B9


forces=json.loads((root9/'forces.json').read_bytes())
beam=np.zeros((5,5));beam[:4,:4]=np.kron(np.linalg.inv([[flex,10*b],[10*b,100*c]]),np.eye(2));beam[4,4]=kn
area=np.pi*(16-3.44**2)
def solve_part(num,r,n,P,ecc):
 a=forces[num];q=lambda k:np.array(a[k])
 dead=int(r['dead']);i=int(r['idx']);f=q('f');m=q('M');u=q('u');h=m+np.cross(e,f*32.5)
 H=np.array([h[2],-h[0]])
 target=np.r_[f,(m+4*np.cross(e,f))/32]
 dx=.025;x0=np.arange(round(5.6/dx))*dx-2.8+.5*dx;xb=x0>-1
 T9=np.c_[np.tile(u,(len(x0),1)),(x0[:,None]+1)*np.cross(e,u)/32]*xb[:,None]
 z=np.c_[np.ones(len(x0)),x0];K9=5e4*np.ones(27)
 if dead>=0:K9[3*dead:3*dead+3]=0
 off=t*(float(r['err'])*.001*np.array([1,-1,-1,-1,-1,-1]))[:,None]
 Q=q('Q');mm=q('m')
 start=np.r_[q('d'),q('bearing'),q('w'),q('rear'),np.c_[flex*Q+b*mm,10*(b*Q+c*mm),q('N')*km/joint/kn].ravel()]
 # frozen center shift at shoulder, sensitivity only
 diff=q('rear')[4:]/53-(b*Q+c*mm)
 shift=ecc*(Q/np.linalg.norm(Q,axis=1)[:,None]*.04-.9*diff)
 ph=np.arange(24*n)*2*np.pi/(24*n);unit=np.c_[np.cos(ph),np.sin(ph)]
 dot=shift@unit.T
 r2=(dot+np.sqrt(3.44**2+dot**2-(shift**2).sum(1)[:,None]))**2
 rad=np.sqrt(r2[:,:,None]+(16-r2[:,:,None])*(np.arange(n)+.5)/n)
 pts=(rad[:,:,:,None]*unit[None,:,None,:]).reshape(6,-1,2)
 dA=np.repeat((16-r2)*np.pi/(len(ph)*n),n,axis=1)
 assert max(abs(dA.sum(1)-area))<1e-9
 def eq(y,detail=False):
  d=y[:6];bear=y[6:8];w=y[8:11];s=y[11:14];v=y[14:17];a1=v[1:]/53
  strip=55000*dx*np.maximum(0,z@bear+T9@d-.001*float(r['gap'])*xb)
  q9=K9*(G.T@d-D@w);loc=y[17:].reshape(6,5)
  delta=s[:2]+t*s[2]-off-loc[:,:2]
  shear=20000*np.maximum(0,1-.04/np.maximum(1e-15,np.linalg.norm(delta,axis=1)))[:,None]*delta
  Z=A6@v+B6@w;tilt=a1-loc[:,2:4]/10
  pressure=(P+kc*((Z-loc[:,4])[:,None]+np.einsum('ijk,ik->ij',pts,tilt)))/area
  loads=np.maximum(pressure,0)*dA
  moment=np.einsum('ijk,ij->ik',pts,loads)
  bolt=P-kb*Z;normal=loads.sum(1);net=normal-bolt
  res=np.r_[G@q9+T9.T@strip-target,z.T@strip+[-R[i],1e6*bear[1]],-D.T@q9+B6.T@net+4e4*(B6.T@B6)@w,shear.sum(0)-f[[0,2]],(shear*t).sum()-m[1]/53,A6.T@net+np.r_[0,moment.sum(0)/53]-np.r_[f[1],H/53],(loc@beam-np.c_[shear,moment/10,normal-P]).ravel()]
  if not detail:return res
  assert min(bolt)>0
  contact=((pressure>0)*dA).sum(1)/area
  t2=np.arange(8192)*2*np.pi/8192
  ux=np.c_[np.cos(t2),np.sin(t2)];ds=shift@ux.T
  low=ds+np.sqrt(3.44**2+ds**2-(shift**2).sum(1)[:,None])
  a0=(P/kc+Z-loc[:,4])[:,None];grad=tilt@ux.T
  hit=np.clip(-a0/np.where(grad==0,1,grad),low,4)
  occ=np.where(grad<0,hit**2-low**2,16-hit**2)
  fraction=np.where(grad==0,np.where(a0>0,16-low**2,0),occ).mean(1)/(16-3.44**2)
  edge=(P+kc*(Z-loc[:,4]-4*np.linalg.norm(tilt,axis=1)))/area
  return dict(row=num,idx=i,sign=r['sign'],err=r['err'],dead=dead,P=P,n=n,ecc=ecc,contact=min(contact),arc=min(fraction),edge=min(edge),j=int(edge.argmin()),bolt=max(bolt),pmax=max((P+kc*(Z-loc[:,4]+4*np.linalg.norm(tilt,axis=1)))/area),res=max(abs(res)))
 def diff(x):return np.array([(eq(x+e)-eq(x-e))/2e-8 for e in np.eye(len(x))*1e-8]).T
 sol=root(eq,start,jac=diff,tol=1e-11,options=dict(diag=np.ones(len(start))))
 v=eq(sol.x,True);assert v['res']<1e-6,v
 return v

