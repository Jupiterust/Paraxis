from pathlib import Path
import csv,hashlib,numpy as np
p=Path('E:/Paraxis/M4LR10_20261217')
def rd(k):return list(csv.DictReader(open(str(k)+'.csv',encoding='utf-8-sig')))
def wr(k,z):
 with open(k+'.csv','w',newline='')as f:
  v=csv.DictWriter(f,fieldnames=list(z[0]));v.writeheader();v.writerows(z)
if not __debug__:raise ValueError
for s in (p/'SHA256.txt').read_text().splitlines():
 h,f=s.split('  ',1);assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h
print('L10 hash',len((p/'SHA256.txt').read_text().splitlines()))
z=np.load('arm/normal.npz');P=z['P'];n=P.copy();n[:,0]=0;n/=np.linalg.norm(n,axis=1)[:,None]
B=np.c_[n,np.cross(P,n)];D=B[:,[1,2,4,5]]
assert np.max(abs(D-z['D']))<1e-10
M=np.load('arm/map.npz');w=M['w'];F=M['F'];A=z['A'];fi=np.load('arm/fields.npz')
f=F[:,:,None]*n+(w[:,[0,3]]@np.load('arm/mesh.npz')['wrhs'].T).reshape(len(w),-1,3)
err=np.max(abs(np.c_[f.sum(1),np.cross(P,f).sum(1)]-w),axis=1)
ub=F@z['H'].T+w[:,[0,3]]@z['M'].T
assert abs(ub-fi['ub'].T).max()<1e-8
r=rd('arm/contact');X=M['x']@D.T-ub
col=lambda k:np.array([float(t[k]) for t in r])[:,None]
pc=np.maximum(0,X-col('clearance')-col('relief')*(P[:,0]/7)**2)*col('k')
perr=abs(pc-F/A).max(1)
assert max(err)<1e-6 and max(perr)<1e-6 and abs(pc.max(1)-col('pmax').ravel()).max()<1e-6
src={(t['tag'],t['motor'],t['mirror'],t['ix']):t for t in rd(p/'eyes10') if t['part']=='C2'}
# sweep 30-degree strips every 5 degrees, use port resultant and root moment on journal-parallel inner wall
theta=np.arctan2(n[:,2],n[:,1]);a=np.arange(0,360,5)*np.pi/180
sector=(np.abs(np.angle(np.exp(1j*(theta-a[:,None]+1e-10))))<np.pi/12)
audit=[]
for i,t in enumerate(r):
 v=src[tuple(t[h] for h in ('tag','motor','mirror','ix'))]
 assert np.max(abs(w[i]-[float(v[h]) for h in ('Fx','Fy','Fz','Mx','My','Mz')]))<1e-6
 row=dict(i=i,tag=t['tag'],p=pc[i].max(),maxVM=fi['Y'][:,i].max(),eq=err[i],contact=perr[i],outer2=F[i,abs(P[:,0])>5].sum()/F[i].sum())
 for depth,key in [(1.68,'deep'),(.50,'short')]:
  arm=depth-7-P[:,0]
  strip=sector*F[i]*(arm>0)*np.cos(theta-a[:,None])/(7.02*np.pi/6)
  Q=strip.sum(1);T=strip@arm
  vm=np.hypot(6*T/.75**2,np.sqrt(3)*1.5*Q/.75)
  row[key]=max(vm);row[key+'Deg']=5*vm.argmax()
 audit.append(row)
wr('audit',audit)
print('maxerr',max(err),max(perr));print(audit[23])
for k in ['deep','short','p','maxVM']:print(k,max(audit,key=lambda t:t[k])['i'],max(t[k]for t in audit))
l=rd('frame/wing');werr=0
t0=rd(p/'summary10')
for t in l:
 b=float(t['b']);d=2.05 if t['style']=='R10'else 1.99
 T=max(float(z['T']) for z in t0 if z['tag']==t['tag'])/(2 if t['mode']=='pair' else 1)
 hi=(2.245**2-d*d)**.5 if t['mode']=='biased' else b/2
 A0=np.mean((2.245**2-(hi-(np.arange(5000)+.5)*b/5000)**2)**.5-d)*b
 vm=np.hypot(T*float(t['arm'])/(b*.875**2/6),np.sqrt(3)*1.5*T/(b*.875))
 werr=max(werr,abs(vm-float(t['vm'])),abs(T/A0-float(t['p'])))
assert werr<2e-5
print('wing',len(l),werr,max(float(t['T'])for t in l))
# separate root station and section modulus effects
sec=[];base=rd(p/'section10')
for tag in sorted(set(a['tag']for a in base)):
 z=np.load(p/(tag+'.npz'));w=z['w']
 for i,name in enumerate(['LC','LD','RC','RD']):
  F=w[2*i+1];s=81.95 if i<2 else 81.42
  N=np.maximum(abs(F[0]),abs(F[0]+w[2*i,0]));V=np.hypot(F[1],F[2])
  B=np.hypot(F[4]+(s-73)*F[2],F[5]-(s-73)*F[1])
  def stress(d):
   A=np.pi*(d*d-64)/4;Z=np.pi*(d**4-4096)/(32*d)
   return np.hypot(N/A+B/Z,np.sqrt(12)*V/A)
  j=stress(12).argmax()
  sec.append(dict(tag=tag,key=name,ix=z['ix'][j],flip=z['flip'][j],s=s,vm12=stress(12)[j],vm13=stress(13)[j],oldPairPeak=max(float(x['nom']) for x in base if x['tag']==tag and x['station']==name)))
wr('shaft',sec)
for tag in ['RN','RS','all']:
 print(max([t for t in sec if t['tag']==tag or tag=='all'],key=lambda t:t['vm12']))
# force both primary flange and retained end in assumed same direction for an upper screen
R=rd(p/'hub/ring10')
fpeak=max(float(t['ring'])+float(t['washer'])for t in R)
print('pin demand',fpeak)
pins=[]
for style,D,L,Rout in [('P',1.32,.0,7.6),('N',1.2,.0,10.)]:
 for planes in [1,2]:
  for far in [0,1]:
   e=(Rout-4) if far else (Rout+5.51-4-5.5)/2
   Q=fpeak/planes
   pins.append(dict(style=style,planes=planes,outer=far,F=fpeak,e=e,bend=32*Q*e/(np.pi*D**3),avgShear=4*Q/(np.pi*D**2),pinBearing=Q/(1.5*D)))
wr('pins',pins);print(pins[:4])

