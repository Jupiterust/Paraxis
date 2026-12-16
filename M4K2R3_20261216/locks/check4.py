from pathlib import Path
from math import pi,sqrt,hypot
import csv,hashlib,json
from itertools import product
import numpy as np
p=Path(__file__).resolve().parent
z=Path('E:/Paraxis/M4K2R2_20261216');e=z.parent
mc={}
def read(k,name,expected):
 m=k/'SHA256.txt';assert hashlib.sha256(m.read_bytes()).hexdigest().upper()==expected
 d={y:x for x,y in [l.split('  ',1) for l in m.read_text(encoding='utf-8-sig').splitlines()]}
 b=(k/name).read_bytes();assert hashlib.sha256(b).hexdigest().upper()==d[name]
 mc[(k/name).relative_to(e).as_posix()]=d[name]
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def K3(n):return read(z,n,'462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
def K2(n):return read(e/'M4K2_20261216',n,'CC7AF9A2F3CFDF45E8106922A446D1E6D81CDDC50E9A1B78B1FF38DA9A35B27D')
def write(n,r):
 with (p/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
bands=[r for r in K3('shift/bands.csv') if r['tag']=='D10'];assert len(bands)==1408
hs=[]
for r in bands:
 f=abs(float(r['thrust']));h=1.6;R=6.75;ri=6.03;rr=4.98;b=2*pi*rr
 hs.append(dict(i=r['i'],arm=r['arm'],k=r['k'],share=r['frac'],thrust=f,pAvg=f/(pi*(R**2-ri**2)),headBending=6*f*(R-rr)/(b*h*h),headShear=1.5*f/(h*b),pinAxial=f/(pi*(rr**2-3.02**2))))
write('heads.csv',hs)
for j in 'CD':
 for foot in [True,False]:
  c=[r for r in hs if r['arm']==j and (int(r['i'])<96)==foot]
  print(j,foot,*[round(max(r[k] for r in c),4) for k in list(c[0])[4:]])
print('blank',1.65*(6.8**2-3**2)/(5**2-3**2),'extra mass',2*pi*1.65*(6.8**2-5**2)*.00785)
# narrow bushing tolerances for post-fit bore; axial nominal endplay windows
for a in [.005,.010,.015,.020]:
 print('ax',a,'positive',.15-5*a,'neg',.15-7*a,'ret',.7-.15-7*a-5*a)
# Optional OC pin selected interference into core (new core cross-bore, not on existing part).
ol=K3('retention/OC.csv')
oc=[]
for r in ol:
 if r['mode']!='adjust_fit':continue
 tilt=float(r['angle_mrad'])*.001;dc=float(r['offset']);B=11.01
 for mode,dmin,dmax,c,drift in [('loose',2.997,3,.014,.020),('retained',3.004,3.007,0,.020),('retained_40',3.004,3.007,0,.040)]:
  h=(3.27-dmax)/2;hmax=(3.29-dmin)/2
  fit=h-hypot(tilt*B,dc)-c*B/9.3-.010
  sh=.29-hmax-c*B/9.3-.010-tilt*B
  hd=.095-.020-dc-2.41*(tilt+c/9.3)-drift
  if mode=='loose':assert abs(hd+.01-float(r['head_drift20']))<1e-8
  oc.append(dict(i=r['id'],k=r['k'],mode=mode,hole=fit,shoulder=sh,head=hd,bend=float(r['A'])*3*32/pi/dmin**3))
write('oc.csv',oc)
for mode in ['loose','retained','retained_40']:
 c=[v for v in oc if v['k']=='20000' and v['mode']==mode]
 print(mode,*[round(min(r[k] for r in c)*1e3,3) for k in ['hole','shoulder','head']],max(r['bend'] for r in c))
# DP05
dp=K2('return_dp.csv');assert len(dp)==10560
R=(sqrt(65)+sqrt(14.25))/2;b=sqrt(65)-sqrt(14.25)-.30;L=4.6
def face(M,k,dr,dx,n,rx,rz,frac):
 u=(np.arange(n)+.5)/n;D=L*b/n**2;r=R+b*(u[:,None]-.5)
 def edge(u):return np.maximum(0,1-(.5-abs(u-.5))/frac)**2
 G=u[:,None]*dr+u[None,:]*dx+rx*edge(u[:,None])+rz*edge(u[None,:])
 o=G.ravel().argsort();w=(k*D*np.broadcast_to(r,G.shape)).ravel()[o];t=G.ravel()[o]
 h=np.min((M+np.cumsum(w*t))/np.cumsum(w))
 Q=k*np.maximum(h-G,0)
 assert abs(D*(Q*r).sum()-M)<1e-6
 return dict(peak=Q.max(),edge=max(Q[0].max(),Q[-1].max(),Q[:,0].max(),Q[:,-1].max()),contact=(Q>0).mean(),root=4*D*(Q*(5-L*u[None,:])).sum()/154.6739642347583)
old=K3('retention/combo.csv')
results=[]
for foot,end in product([True,False],'DP'):
 sub=[r for r in dp if (int(r['id'])<96)==foot and r['end']==end]
 mx=max(abs(float(v['T'])) for v in sub)
 high=[r for r in sub if abs(float(r['T']))>.95*mx]
 F=max(max(abs(float(r['ta'])),abs(float(r['tb']))) for r in sub)
 for k,err,kind,share in product([5000,15000,30000],[.002,.005],['K03','wide','end','combo'],['pair','single']):
  slope,rx,rz,frac={'K03':(.0022,.003,.003,.1),'wide':(.0022,.003,.003,.2),'end':(.0022,.003,.006,.2),'combo':(.00225,.0015,.006,.2)}[kind]
  dr=max(abs((.02+abs(float(r['T']))/R/253006.10365360818)/(2*R)-slope)*b for r in high)+err
  dx=max((float(r['gap'])+abs(float(r['near'])-float(r['far']))/float(r['k']))*L/35 for r in high)+err
  for s,t in product([-1,1],repeat=2):
   M=F*R if share=='pair' else mx
   q=face(M,k,s*dr,t*dx,120,rx,rz,frac)
   results.append(dict(foot=foot,end=end,k=k,err=err,kind=kind,share=share,M=M,dr=s*dr,dx=t*dx,**q))
   if kind=='K03' and share=='pair':
    y,=[z for z in old if z['foot']==str(foot) and z['end']==end and float(z['k'])==k and float(z['err'])==err and float(z['slope'])==.0022 and float(z['rel'])==.003 and s*float(z['dr'])>0 and t*float(z['dx'])>0]
    assert abs(float(y['peak'])-q['peak'])<1e-5
write('relief.csv',results)
for foot,err,share,kind in product([True,False],[.002,.005],['pair','single'],['K03','wide','end','combo']):
 c=[r for r in results if all(r[k]==v for k,v in [('kind',kind),('foot',foot),('err',err),('share',share)])]
 print(foot,err,share,kind,*[round(fn(r[k] for r in c),3)for fn,k in [(max,'peak'),(max,'edge'),(min,'contact'),(max,'root')]])
(p/'source.json').write_text(json.dumps(mc,indent=1))


