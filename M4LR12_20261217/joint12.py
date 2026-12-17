"""Two concentric Timoshenko beams, radial contact stations in local y,z via isotropic gap norm."""
import numpy as np,csv
from pathlib import Path
p=Path('E:/Paraxis/M4LR10_20261217')
def table(n):return list(csv.DictReader(open(str(n)+'.csv',encoding='utf-8-sig')))
def write(n,rr):
 with open(n+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def shear(s,t,d,r):
 I=np.pi*(d**4-r**4)/64;A=np.pi*(d*d-r*r)/4
 a=np.minimum.outer(s,t);b=np.maximum.outer(s,t)
 return a*a*(3*b-a)/(6*210000*I)+a/(.9*210000/2.6*A)
def evaluate(k,F,N,K,gap,n):
 a,b=(65.42,81.95) if k[0]=='L' else(65.95,81.42)
 # positive local cantilever length u=b-s. rigid at b for both. contact over sleeve length.
 L=b-a;h=L/n;x=(np.arange(n)+.5)*h
 H=shear(x,x,12,8);S=shear(x,x,14,12.02)
 # physical y,z forces and their first moments about s=73. linear distribution over 14 mm
 u,w=np.polynomial.legendre.leggauss(24);s=73+7*u
 f=w[:,None]*7*(F[1:3]/14+np.outer(12*(s-73)/14**3,[F[5],-F[4]]))
 ext=shear(x,b-s,14,12.02)@f
 R=np.zeros((n,2));A=H+S+np.eye(n)/(K*h)
 # solve 1/2 R' A R -R' ext + gap * sum |Ri| by proximal iterations on compliance
 q,v=np.linalg.eigh(A);step=1/q.max()
 def prox(z):
  j=z-step*(A@z-ext);return j*np.maximum(0,1-gap*step/np.maximum(np.linalg.norm(j,axis=1),1e-30))[:,None]
 W=R.copy();beta=(np.sqrt(q.max())-np.sqrt(q.min()))/(np.sqrt(q.max())+np.sqrt(q.min()))
 for it in range(30000):
  r=prox(W)
  W=r+beta*(r-R);R=r
  if it%20==0 and abs(R-prox(R)).max()/step<1e-10:break
 rel=ext-(S+H)@R
 e=max(abs(np.linalg.norm(R,axis=1)-K*h*np.maximum(0,np.linalg.norm(rel,axis=1)-gap)))
 assert e<1e-5,e
 M=(b-s)@f; Mr=x@R;Msl=M-Mr
 assert np.max(abs(M-((b-73)*F[1:3]-[F[5],-F[4]])))<1e-7
 Z=lambda d,r:np.pi*(d**4-r**4)/32/d
 B=np.linalg.norm(M)
 # full circular contact, affine pressure distribution, zero minimum
 R0=7.;ri=6.01;A0=np.pi*(R0**2-ri**2);e0=(R0**2+ri**2)/(4*R0)
 Mc=np.linalg.norm(Msl)
 return dict(preload=Mc/e0,nonnegative=Mc/R0,maxPressure=2*Mc/(e0*A0),gap=gap,K=K,n=n,nom=B/Z(12,8),M=B,shaft=np.linalg.norm(Mr)/Z(12,8),sleeve=np.linalg.norm(Msl)/Z(14,12.02),sleeveShare=np.linalg.norm(Msl)/B,tip=np.linalg.norm(rel[-1]),active=(np.linalg.norm(R,axis=1)>1e-7).sum(),maxLine=np.max(np.linalg.norm(R,axis=1))/h,law=e,it=it,forceErr=np.linalg.norm(f.sum(0)-F[1:3]))
if __name__=='__main__':
 rr=[]
 for rec in table(p.parent/'M4LR11_20261217'/'shaft'):
  if rec['tag']not in ['RN','RS','RF','RE','edge14','edge41']:continue
  z=np.load(p/(rec['tag']+'.npz'));i=['LC','LD','RC','RD'].index(rec['key'])
  j=np.where((z['ix']==int(rec['ix']))&(z['flip']==float(rec['flip'])))[0][0]
  for n,K,gap in [(32,5e4,.010),(64,5e4,.010)]+[(48,k,q)for k in [1e4,5e4,2e5]for q in [0,.005,.010,.02]]:
   r=evaluate(rec['key'],z['w'][2*i+1,:,j],None,K,gap,n)
   rr.append(dict(**rec,**r))
 write('joint',rr)
 print(len(rr),max(x['law'] for x in rr),max(x['it']for x in rr))
 for x in rr:
  if x['tag']=='RS' and x['key']=='LC' and x['K']==5e4:print(*(round(x[t],5)for t in ['n','gap','nom','shaft','sleeve','active','tip','maxLine']))

