from pathlib import Path
import hashlib,sys
from itertools import product
from time import perf_counter
from math import atan2,sqrt,acos,degrees,radians,cos,sin,pi,hypot
base=Path('E:/Paraxis/M4LR17_20261217')
ref=(base/'joint17.py').read_bytes()
assert hashlib.sha256(ref).hexdigest().upper()+'  joint17.py' in (base/'SHA256.txt').read_text().splitlines()
new=ref.decode('utf-8-sig').replace('return dict(P0=P0,Et=Et,','return dict(z0=v[-3],ux=theta[0,0],uy=theta[0,1],P0=P0,Et=Et,')
assert new!=ref.decode('utf-8-sig')
Path('observed19.py').write_text(new,encoding='utf-8')
from observed19 import *
cat=list(cases())
assert len(cat)==24
def segment(r,a):
 if a>=r:return 0.
 if a<=-r:return pi*r*r
 return r*r*acos(a/r)-a*sqrt(r*r-a*a)
def arc(x):
 return degrees(2*acos(max(-1,min(1,x))))
def met(u):
 z,a,b=(u[k]for k in ('z0','ux','uy'))
 T=hypot(a,b)
 x=z/max(1e-40,T)
 gap=1e3*max(0,R*T-z)
 assert abs(gap-max(0,-u['rootSign_um']))<1e-10
 # shift to axis parallel to pressure gradient, centre of unloaded region points along −gradient
 fraction=(segment(R,x)-segment(ri,x))/area
 maxp=5e4*(z+R*T)
 assert maxp>=u['rootPeak']-1e-8
 # full contact threshold in force-normalized moment v = R theta k / (P/A)
 e=u['root']/u['P']
 return dict(gap=gap,openPct=100*fraction,outerDeg=arc(x/R),innerDeg=arc(x/ri),centreDeg=degrees(atan2(-b,-a))%360 if gap>0 else '',maxp=maxp,e=e,fullE=(R*R+ri*ri)/(4*R),reqN=u['root']*4*R/(R*R+ri*ri))
modes=[('nom',2550,1,1.02),('hi',2690,0,0),('loss',2550,1.5,1.02),('back',2550,1,1.20),('margin',2550,1.10,1.02),('clamp',3000,0,0),('fixed',3000,0,0)]
init=[];rest=[];rows=[]
@lru_cache(None)
def zero(side,p,clock,n):
 r=calc(side+'C',np.zeros(6),p,210000,phase=clock,n=n,nt=3*n,nr=6 if n==48 else 10)
 init.append(dict(side=side,clock=clock,**met(r),**r))
 return r
@lru_cache(None)
def free(side,label,p,h,turn,clock,az,n):
 kw=dict(phase=clock-turn,offset=(4*cos(radians(az)),4*sin(radians(az))),n=n,nt=3*n,nr=6 if n==48 else 10)
 if label!='fixed':kw.update(imposed=zero(side,p,clock,n)['delta'],settle=.001*h+turn/720)
 r=calc(side+'C',np.zeros(6),p,210000,**kw)
 rest.append(dict(side=side,mode=label,h=h,turn=turn,clock=clock,az=az,**met(r),**r))
 return r['P'],kw
def run(c,F,pars,clock,az,n=48,rec=None):
 label,p,h,turn=pars
 ret,kw=free(c['key'][0],label,p,h,turn,clock,az,n)
 u=calc(c['key'],F,p,210000,record=rec,**kw)
 return dict(**c,mode=label,h=h,turn=turn,clock=clock,az=az,ret=ret,**met(u),**u)
if __name__=='__main__':
 start=perf_counter()
 for pars in modes:
  part=[run(c,F,pars,clock,az)for (c,F),clock,az in product(cat,range(0,360,60),range(0,360,45))]
  rows.extend(part)
  top=max(part,key=lambda t:t['gap'])
  print(pars[0],len(rows),round(perf_counter()-start,2),[round(max(t[k]for t in part),4) for k in ['gap','openPct','maxp','P','e','reqN']],min(t['P'] for t in part),min(t['ret'] for t in part),sum(t['gap']>0 for t in part),[top[k] for k in ['tag','key','clock','az','centreDeg']],flush=True)
  write('loaded',rows);write('zero',init);write('rest',rest)
 print('done',len(rows),len(init),len(rest))
