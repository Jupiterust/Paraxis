from math import *
import numpy as np,csv,hashlib
from pathlib import Path
from itertools import product
p=Path('E:/Paraxis/M4LR10_20261217')
def rd(n):return list(csv.DictReader(open(n+'.csv',encoding='utf-8-sig')))
def wr(n,rows):
 with open(n+'.csv','w',newline='')as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
a=dict((s[1],s[0])for s in [v.split('  ',1)for v in (p/'SHA256.txt').read_text().splitlines()])
for v in ['L10R_E0.step','L10R_E0.csv','frame/retain10.py','frame/wing10.py','summary10.csv']:
 assert hashlib.sha256((p/v).read_bytes()).hexdigest().upper()==a[v]
f=rd((p/'summary10').as_posix())
p11=Path('E:/Paraxis/M4LR11_20261217')
check={v.split('  ',1)[1]:v.split('  ',1)[0] for v in (p11/'SHA256.txt').read_text().splitlines()}
for v in ['L11M_E0.step','L11M_E0.csv','frame/retain11.py','frame/wing11.py','frame/wing.csv','frame/retain.csv']:
 assert hashlib.sha256((p11/v).read_bytes()).hexdigest().upper()==check[v]
p12=Path("E:/Paraxis/M4LR12_20261217")
check={v.split("  ",1)[1]:v.split("  ",1)[0] for v in (p12/"SHA256.txt").read_text().splitlines()}
for v in ["L12S_E0.step","L12S_E0.csv","frame/retain12.py","frame/retain.step","frame/retain.csv","frame/wing.csv","frame/tilt.csv"]:
 assert hashlib.sha256((p12/v).read_bytes()).hexdigest().upper()==check[v]
old=rd((p12/"frame/wing").as_posix())
fit=[]
for shaft,head,ear,shoe,key,groove in product((4.49,4.51),(4.49,4.51),(4.53,4.55),(4.585,4.595),(3.865,3.875),(3.77,3.79)):
 a=(ear-shaft)/2
 fit.append(dict(shaft=shaft,head=head,ear=ear,shoe=shoe,key=key,groove=groove,linked=int(shaft==head),radial=a,gapS=(shoe-head)/2-a,gapK=(key-groove)/2-a,overlap=head/2-(key-groove/2),backlever=2.380+(shoe-head)/2-groove/2,land=2.370-ear/2-a-(shoe-head)/2))
wr('fit',fit)
print([(k,min(i[k]for i in fit),max(i[k]for i in fit))for k in ['gapS','gapK','overlap','backlever','land']])
R=2.245
def area(d,b,biased):
 def z(y):return (y*sqrt(R*R-y*y)+R*R*asin(y/R))/2-d*y
 hi=sqrt(R*R-d*d) if biased else b/2
 return z(hi)-z(hi-b)
def stress(F,t,b,L):
 return F/b*hypot(6*L/t**2,sqrt(6.75)/t)
rows=[];pin=[];offset=[]
for tag in sorted(set(t['tag']for t in f)):
 c=max((t for t in f if t['tag']==tag),key=lambda r:float(r['T']))
 T=float(c['T'])
 for style,r,W,s,S in [('R10',1.945,3.995,2.385,3.075),('R11',1.885,3.875,2.375,2.575),('R12',1.885,3.865,2.375,2.675),('R13',1.885,3.875,2.380,2.680)]:
  d=W-r;t=.875;span=S-s
  for n,b,mode in [(2,1.2,'pair'),(1,1.2,'one'),(1,1.5,'spread'),(1,.6,'half'),(1,.6,'biased')]:
   ecc=.0525 if style=='R13' else .0475;arm=s+ecc-r;A=area(d,b,mode=='biased')
   v=stress(T/n,t,b,arm);p0=T/n/A
   rows.append(dict(tag=tag,pose=c['pose'],flip=c['flip'],style=style,t=t,T=T,mode=mode,arm=arm,b=b,vm=v,p=p0,As=A,band=span,pad_nom=T/n/b/span,pad_quarter=T/n/b/span*4,vm_mid=stress(T/n,t,b,arm+span/2),minGrooveRadius=r,maxForkWidth=W))
   if style!='R13':
    ref=next(u for u in old if u['tag']==tag and u['style']==style and u['mode']==mode)
    assert abs(v-float(ref['vm']))<1e-7 and abs(p0-float(ref['p']))<1e-7
   for spot,z in [('inner',s),('mid',(s+S)/2),('outer',S+.010)]:
    offset.append(dict(tag=tag,mode=mode,style=style,loc=spot,R=z,L=z+ecc-r,vm=stress(T/n,t,b,z+ecc-r)))
  for bore in [1.,1.5,1.51]:
   A=pi*(r*r-bore**2)
   Z=pi*(r**4-bore**4)/(4*r)
   pin.append(dict(tag=tag,style=style,boreRadius=bore,web=r-bore,area=A,Z=Z,axial=T/A,bending=T*2.255/Z,combined=T/A+T*2.255/Z,nominalEndShear=T/(2*pi*r*.80)))
wr('wing',rows);wr('pin',pin);wr('offset',offset)
for k in [rows,offset,pin]:
 for r in k:
  if r['tag']=='RN'and (('mode'in r and r['mode'] in ('one','biased') and (k is rows or r['mode']=='one'))or ('boreRadius'in r and r['boreRadius']==1.51)):print(r)
# Two pin grooves accepting the same rigid key. Conservative stack in the table.
seq=[]
for e in [.005,.010,.015]:
 for bound in [.005,.010]:
  for h,land,z,w,t in product([.25-bound,.25+bound],[.010,.020],[.27-bound,.27+bound],[.92-bound,.92+bound],[.875,.885]):
   gap=min(.27-bound+.92-bound-t,z+w-t)-max(.27+bound,z,h+land+e)
   seq.append(dict(bound=bound,flat=e,z=z,w=w,t=t,plate=h,land=land,gap=gap))
wr('axial',seq)
print('fit',min(r['gap']for r in seq if r['bound']==.005 and r['flat']==.01))


