"""M4-L16. J3 axial ring, no robot solve. Units N, mm, MPa."""
import csv, math as m, hashlib, itertools
from pathlib import Path
import numpy as np
b=Path('E:/Paraxis/M4LR15_20261217')
files={k:h for h,k in [l.split('  ',1)for l in (b/'SHA256.txt').read_text().splitlines()]}
def read(k):
 f=k+'.csv'
 assert hashlib.sha256((b/f).read_bytes()).hexdigest().upper()==files[f]
 return list(csv.DictReader((b/f).open(encoding='utf-8-sig')))
def save(k,data):
 with open(k+'.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,data[0]);w.writeheader();w.writerows(data)
 print(k,len(data))
def A(i,o):return m.pi*(o**2-i**2)
def I(i,o):return m.pi*(o**4-i**4)/4
a=A(6.01,7);j=I(6.01,7);E0=210000.
cfg={'S54':(6.05,6.95,7),'N':(6.09,6.92,6.95)}
r=read('retained')
C0={s:float(next(t for t in r if t['side']==s and t['Et']=='210000'and t['p']=='2500'and float(t['lead'])==0 and float(t['h'])==0)['d0'])*400 for s in 'LR'} # um/kN
assert abs(C0["R"]-4.9712739)<1e-6
sizes=[]; axial=[]; tol=[]; con=[]
for case,(ri,ro,p) in cfg.items():
 B=A(ri,ro);J=I(ri,ro)
 dm=.00785*4*(.54*B-.36*a-.18*A(5.95,p))
 sizes.append(dict(case=case,B=B,I=J,ringVol=.54*B,ringG=.54*B*.00785,sleeveLoss=.36*a,pocketLoss=.18*A(5.95,p),delta4g=dm,threadWeb=5.95-5.51,radialGap=p-ro))
 for side,E,K,n in itertools.product('LR',[210000,110000,75000],[25000,50000,100000],[1,2]):
  # two independent interfaces assumed same stiffness. n=1 is only comparison with one effective contact.
  comp=.54/E-.36/E0*B/a
  bulk=comp/B*1e6
  face=(n/B-1/a)/K*1e6
  C=C0[side]+bulk+face+(1/K-1/50000)/a*1e6
  for h in (2,5):
   for extra in (0,1,2):
    axial.append(dict(case=case,side=side,E=E,K=K,n=n,h=h,extra=extra,C0=C0[side],bulk=bulk,face=face,C=C,ret=max(0,2500-1000*(h+extra)/C),
     hAllowed=.5*C,ringStrain=2500/B/E,radialPoisson=.3*2500/B/E*ro*1000,
     shift2500=.54*2500/B/E*1e3,angle6mrad=6000*(n/K+.54/E)/J*1e3,bulkStress=2500/B,materialGain=bulk/(face+bulk)))
 for tolR,d in itertools.product([0,.005,.010,.015],[0,.015,.035,.060]):
  # independent tolerance in radius, pocket and ring centers concentric, d measured sleeve axis to cap groove
  clearanceMin=min(p-ro,ri-5.95)-2*tolR
  w=min(p-ro,ri-5.95)+2*tolR
  # independent extrema accounting for ring OD correlation
  # ring inner edge min occurs ri small, OD small; outer edge independent of OD if groove controls
  im=ri-tolR-max(6.01+tolR+d,0)-min(p+tolR-(ro-tolR),ri-tolR-5.95+tolR)
  om=7-tolR-d-min(p+tolR,ro+tolR+ri+tolR-5.95+tolR)
  tol.append(dict(case=case,tolR=tolR,d=d,gmin=clearanceMin,wmax=w,inner=im,outer=om,full=min(im,om)))
 for t,F in itertools.product([.25,.35,.45,.50],[2000,2500,3000]):
  dr=ro-ri-.10;w=ro-ri
  D=210000*t**3/(12*(1-.3**2));K=2*m.pi*D*m.log(ro/ri)/dr**2
  con.append(dict(case=case,t=t,F=F,w=w,span=dr,freeRise=.54-t,stressNeed=3*F*dr/(m.pi*w*t*t),stressBlock=2*F*dr/(m.pi*w*t*t),trialK=K,trialDisp=F/K,trialFlat=K*(.54-t)))
save('sizes',sizes);save('axial',axial);save('fit',tol);save('disc',con)
r=[t for t in read('assembly') if t['Et']=='210000'and t['P0']=='2500']
loads={}
for h in ('0','0.002','0.005'):
 s=[t for t in r if t['settle']==h];assert len(s)==144
 for mode in ('ecc','high'):
  t=max(s,key=lambda t:float(t['cap'])/float(t['P']) if mode=='ecc'else float(t['P']))
  loads[mode+h]=t
def calc(case,d,off,P,M,n=720):
 ri,ro,p=cfg[case]
 # x relative to cap axis, d positive from cap to sleeve, off from cap to ring
 th=(np.arange(n)+.5)*2*m.pi/n
 c=np.cos(th)
 def rho(delta,R):return delta*c+np.sqrt(R*R-delta*delta*(1-c*c))
 lo=np.maximum(ri,rho(d-off,6.01));hi=np.minimum(ro,rho(d-off,7))
 assert np.all(hi>lo) and abs(off)+ro<=p+1e-9 and ri-abs(off)>=5.95-1e-9
 # Exact radial moments for piecewise linear unilateral pressure.
 def moments(l,u):
  a=(u*u-l*l)/2;b=c*(u**3-l**3)/3
  aa=a.sum()*2*m.pi/n
  mx=(off*a+b).sum()*2*m.pi/n
  i=((off*off*a+2*off*b)+c*c*(u**4-l**4)/4).sum()*2*m.pi/n
  return np.array([[aa,mx],[mx,i]])
 G=moments(lo,hi);z=np.array([P,M])
 g=G
 for it in range(20):
  q,j=np.linalg.solve(g,z)
  u0=q+j*off;v=j*c;v0=u0+v*lo;v1=u0+v*hi
  mask=(v0<=0)&(v1<=0)
  cut=-u0/np.where(abs(v)<1e-20,1.,v)
  ll=np.where((v0<0)&(v1>0),cut,lo)
  hh=np.where((v1<0)&(v0>0),cut,hi)
  hh[mask]=ll[mask]
  g=moments(ll,hh);err=max(abs(g@np.array([q,j])-z))
  if err<1e-7:break
 assert err<1e-7
 return dict(area=G[0,0],loss=1-G[0,0]/A(ri,ro),openFrac=1-g[0,0]/G[0,0],peak=max(max(v0),max(v1)),minimum=min(min(v0),min(v1)),angle=j/50000*1e3,err=err,n=n)
s=[];fine=[]
for k,(ri,ro,p) in cfg.items():
 for (label,u),d,off,sgn in itertools.product(loads.items(),[0.,.015,.035,.060],[0.,p-ro,ro-p],[-1,1]):
  P=float(u['P']);M=sgn*float(u['cap'])
  key=dict(case=k,mode=label,tag=u['tag'],key=u['key'],phase=u['phase'],d=d,off=off,P=P,M=M)
  row=calc(k,d,off,P,M);s.append({**key,**row})
  if d==.035 and off<0:
   rc=calc(k,d,off,P,M,n=5760)
   fine.append({**key,**rc,'delta':rc['peak']-row['peak']})
save('oval',s);save('grid',fine)
print(sizes)
print('max pressure grid diff',max(abs(a['delta'])for a in fine))
for k in cfg:
 print(k)
 for d in [0,.015,.035,.060]:
  z=[t for t in s if t['case']==k and t['d']==d]
  print(d,[(i,round(max(t[i]for t in z),5))for i in ['peak','openFrac','loss','err']])
 print([[round(t[i],4)for i in ['C0','bulk','face','C','ret','radialPoisson','angle6mrad','hAllowed']]for t in axial if t['K']==50000 and t['n']==2 and t['extra']==0 and t['side']=='R'and t['case']==k and t['h']==5])


