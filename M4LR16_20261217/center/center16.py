"""J3 rigid registration challenges. Local coordinates mm, errors um, strains dimensionless."""
from pathlib import Path
import math as m,csv,hashlib
from itertools import product
src=Path('E:/Paraxis/M4LR15_20261217')
sha={a.split('  ',1)[1]:a.split('  ',1)[0]for a in (src/'SHA256.txt').read_text().splitlines()}
def load(k):
 p=src/k
 assert hashlib.sha256(p.read_bytes()).hexdigest().upper()==sha[k]
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def put(k,v):
 with open(k+'.csv','w',encoding='utf-8-sig',newline='')as f:
  c=csv.DictWriter(f,list(v[0]));c.writeheader();c.writerows(v)
 print(k,len(v))
cases=load('loadedFit.csv')
ref=[r for r in cases if float(r['Et'])==210000 and float(r['P0'])==2500 and float(r['deg'])==0]
assert len(ref)==432
def available(alpha,phi):
 q=m.radians(abs(alpha))+phi
 return (14-7600*m.tan(q)-802.5*(1/m.cos(q)-1))*m.cos(q)
def residual(alpha,u):
 return max(0,m.hypot(5+u,5+500*abs(alpha)/360)-9)
for r in cases:
 alpha,phi,D,left=[float(r[s])for s in ('deg','phi','D','left')]
 q=m.radians(alpha)+phi
 assert abs((available(alpha,phi)-D-residual(alpha,0))/m.cos(q)-left)<1e-8
# whole uncertainty chain between same pin line at fixture insertion, release and loaded challenge
out=[];ctrl=[]
for tc,alpha,u in product([3.40,3.45,3.55],[0,.02,.05],[0,2,5]):
 for r in ref:
  phi=float(r['phi']);z=float(r['z'])
  d=z+1000*(tc-1.1)*phi
  gain=available(alpha,phi)-d
  yfree=m.sqrt((9+gain)**2-(5+500*alpha/360)**2)-5 if gain>=0 else None
  out.append(dict(t=tc,deg=alpha,u=u,case=r['tag'],key=r['key'],phase=r['phase'],h=float(r['h'])*1000,
      phi=phi,D=d,setup=available(alpha,0)-residual(alpha,u),release= gain-residual(alpha,u),beforePinY=yfree))
 for h in [0,2,5]:
  v=[r for r in out[-432:] if r['h']==h];assert len(v)==144
  w=min(v,key=lambda t:t['release'])
  ctrl.append(dict(**w,n=len(v),miss0=sum(t['release']<0 for t in v),miss2=sum(t['release']<2 for t in v),miss5=sum(t['release']<5 for t in v)))
put('release',out);put('bounds',ctrl)
for w in ctrl:
 if w['t']==3.45 and w['u']==2:print(w['deg'],w['h'],*[round(w[t],3)if w[t]!=None else '-'for t in ('setup','release','beforePinY','miss2','miss5')])
# guide allowance for coaxial insertion and passive centering challenge
guides=[]
for name,diam,start,end in [('D35',10.40,2.35,5),('short',10.32,4.5,4.9),('full32',10.32,2.35,5),('full34',10.34,2.35,5)]:
 for tc,tol,eps,slope in product([3.40,3.45,3.55],[2,5],[0,.0002,.0006],[0,.0005,.001]):
  g=round((diam-10.30)*500,6)
  thermal=(5150+tol/2)*eps
  low=g-tol-thermal;high=g+tol+thermal
  slopeLoss=max(abs(start-tc),abs(end-tc))*1000*m.tan(slope)+(5150+tol/2)*(1/m.cos(slope)-1)
  transfer=1000*max(0,start-tc)*m.tan(slope)
  # 1um reserved. high independent of angular error, even when slope is zero
  guides.append(dict(design=name,tc=tc,start=start,end=end,diam=diam,g=g,tol=tol,strain=eps,slope=slope,
      low=low,high=high,lowE=low-slopeLoss-1,free6=low-slopeLoss-1-6,
      shortToHole=start-tc-.82-.025 if name=='short' else None,
      maxY=high+transfer,tipY=high+1000*(start-1.1)*m.tan(slope)))
put('guide',guides)
for a in guides:
 if a['tc']==3.45 and a['tol']==5 and a['strain']==.0002 and a['slope']==.0005:print(a['design'],a['lowE'],a['maxY'])
# thread eccentricity and 60 deg flank initial height change, holding reference crossing angle.
faces=[]
for row in load('thread/equivalent.csv'):
 re,ri,r,R,Ri,rb=[float(row[t])for t in ('re','ri','r','R','Ri','rb')]
 for e in [0,1,2,4,6,10,15,20,25]:
  dp=(ri-re)*1000
  lead=500/(2*m.pi)*m.asin(.001*e/r)
  dz=e/m.sqrt(3)
  faces.append(dict(edge=row['edge'],ecc=e,pitch=dp,pitchRemaining=dp-e,rootRemaining=1000*min(Ri-R,r-rb)-e,
     height=dz,lead=lead,opposing=2*dz,pressureBound=50*(dz+lead),rock_mrad=dz/re))
put('pitch',faces)
# diameter-based loose vs measured transfer, no external loads. Fixture exchanges and angles distinct.
a=[]
for tc,deg,h in product([3.40,3.45,3.55],[.02,.05],[0,2,5]):
 for label,gauge,register,loss,move in [('measured',.5,1,.5,2),('loose',3,2,1,3),('releaseFirst',.5,1,2.5,0)]:
  u=gauge+register+loss
  rows=[t for t in ctrl if t['t']==tc and t['h']==h and t['deg']==deg and t['u']==0]
  w,=rows
  free=w['release']-residual(deg,u)-move
  a.append(dict(tc=tc,deg=deg,h=h,mode=label,master=gauge,register=register,withdraw=loss,release=move,
    unpin=available(deg,0)-residual(deg,u),pinNoLoad=available(deg,0)-residual(deg,u)-move,left=free))
put('transfer',a)
