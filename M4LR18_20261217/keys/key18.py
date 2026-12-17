"""Screen only. mm, N, MPa, N*mm. local gap/slope differences in um."""
from math import *
from pathlib import Path
import csv,hashlib,itertools
import numpy as np
base=Path('E:/Paraxis/M4LR17_20261217')
sha={f:h for h,f in (s.split('  ',1) for s in (base/'SHA256.txt').read_text().splitlines())}
def read(f):
 b=(base/f).read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==sha[f]
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def dump(f,q):
 with open(f+'.csv','w',encoding='utf-8-sig',newline='')as h:
  w=csv.DictWriter(h,q[0]);w.writeheader();w.writerows(q)
 print(f,len(q))
v=read("cases17.csv")+read("bias.csv")
force=max(float(t['P'])for t in v)
T=force*.5/(2*pi)
d=max(float(t['drift'])+6400*tan(float(t['theta'])) for t in v)*.001
print("actual d",d)
d=max(d,.01267)
b=6+2350*tan(max(float(t['theta'])for t in v))
assert len(v)==10800 and abs(T-249.0003513)<1e-6
designs=[('W',4.80,1.5,.50,4.00),('thick',4.80,1.5,.80,4.19),('N',4.65,1.5,.8,4.19),('D',4.45,1.5,.8,4.19),('wide',4.65,2,.8,4.19)]
nom=[]
def dims(q,end=5.29):
 name,x,w,h,start=q
 G=.1+.01124069153021642 if name=='W' else end-4.25-.94+.02+d
 land=(start-3.45)-.020-G
 key=(x,sqrt(5.15**2-(w*.5+.03)**2)-x-.05,min(h-.010,land))
 dog=(5.55,.60,.54-G)
 return G,key,dog
for q in designs:
 for end in ([4.85] if q[0]=='W' else [5.29,5.34,5.39]):
  G,key,dog=dims(q,end)
  for a,m in zip(('key','dog'),(key,dog)):
   x,w,h=m
   nom.append(dict(kind=q[0],end=end,part=a,wall=q[1]-.1-3.5,gmax=G,x=x,w=w,h=h,F=T/x,mean=T/x/w/h))
dump('nom',nom)
for a in nom:
 if a['end']<=5.29:print(a['kind'],a['part'],a['w'],a['h'],a['mean'])
# torque spring model. x local radial, z axial, paired normals opposite
def pad(dims,T,k,lag,sx,sz,n):
 x,w,h=dims
 u=(np.arange(n)+.5)/n
 r=np.broadcast_to((x+w*u)[None,:,None],(2,n,n)).ravel()
 gap=np.broadcast_to(30+np.array([-lag/2,lag/2])[:,None,None]+sx*(u[None,:,None]-.5)+sz*(u[None,None,:]-.5),(2,n,n)).ravel()
 a=w*h/n**2
 o=np.argsort(gap/r)
 # ascending activation angle; phi(T) in mrad
 def close(T):
  ang=(T*1000/(k*a)+np.cumsum((gap*r)[o]))/np.cumsum((r*r)[o])
  return ang.min()
 phi=close(T); ph0=np.min(gap/r)
 p=np.maximum(0,(phi*r-gap)*k*.001)
 t=float(a*p@r)
 assert abs(t-T)<1e-8
 F=p.reshape(2,-1).sum(axis=1)*a
 return dict(turn=degrees(phi*.001),deflect=degrees((phi-ph0)*.001),pmax=p.max(),loaded=np.mean(p>0),firstN=F[0],secondN=F[1],balanceN=abs(F[0]-F[1]),M=t)
rows=[]
for q in [designs[i] for i in (0,2,3)]:
 for torque,k,(lag,sx,sz),n in itertools.product([T,500],[5e4,2e5,5e5],[(0,0,0),(4,0,0),(8,4,4),(8,-4,-4),(8,4,-4),(16,0,0),(0,3,0),(2,3,0),(0,4,0)],[16,48,96]):
  G,key,dog=dims(q)
  p=pad(key,torque,k,lag,sx,sz,n);s=pad(dog,torque,k,lag,sx,sz,n)
  r=dict(kind=q[0],T=torque,k=k,lag=lag,sx=sx,sz=sz,n=n,stop=.1+p['turn']+s['turn'],flex=p['deflect']+s['deflect'])
  for tag,m in [('key',p),('dog',s)]:
   r.update({tag+'_'+a:b for a,b in m.items()})
  rows.append(r)
dump('pad',rows)
fit=[]
for q in designs[2:4]:
 _,key,dog=dims(q)
 for lo,hi in [(15,45),(20,40),(22,38),(25,35)]:
  for phase in [.05,.10,.15,.20]:
   for shift in (b,b+5,b+10):
    for k in [5e4,2e5,5e5]:
     # on at least one side, free travel <= hi + .1; paired across all radii
     def ub(m):
      x,w,h=m
      return degrees(asin((hi+.1+T*1000/(2*k*x*w*h))/(1000*x)))
     ph=phase+ub(key)+ub(dog)
     fit.append(dict(kind=q[0],lo=lo,hi=hi,phase=phase,shift=shift,k=k,fit=lo-shift-6220*sin(radians(phase))-.1,stop=ph,retreat=ph*500/360))
dump('fit',fit)
for name in ['N','D']:
 group=[r for r in rows if r['kind']==name and r['T']==T and r['n']==96 and r['k']==2e5]
 for r in group:
  print(name,*[round(r[v],3)for v in ['lag','sx','sz','key_pmax','dog_pmax','key_balanceN','stop','flex']])
assert all(abs(r['key_M']-r['T'])<1e-7 and abs(r['dog_M']-r['T'])<1e-7 for r in rows)
for n in [16,48]:
 for a in ['key_pmax','dog_pmax','stop']:
  print(a,n,max(abs(r[a]/s[a]-1)for r,s in zip([x for x in rows if x['n']==n],[x for x in rows if x['n']==96],strict=True)))

# static projection at clip face. assume backing to OD; effective full width or 1/2, 1/4.

bridge=[]
for h in [.79,1.14]:
 for P in [69.474,700.,1400.]:
  for L in [2,4,6,8]:
   for factor in [1,2,4]:
    w=6.395-5.185;r=5.79;line=P*factor/(2*pi*r)
    I=w*h**3/12
    bridge.append(dict(h=h,P=P,L=L,f=factor,q=line,press=line/w,bend=line*L**2/8*h/2/I,shear=.75*line*L/(w*h),um=1000*5*line*L**4/384/210000/I,spanLoad=line*L))
dump('bridge',bridge)

# C radial overhang. Unit band of 0.34 mm radial backing. Assume line reaction at inner edge, full circumference or localized. 
toe=[]
for p in [700.,1400.]:
 for factor in [1,2,4]:
  for share in [.25,.5,1.]:
   h=.34
   q=p*share*factor/(2*pi*4.60)
   arm=5.185-4.595
   toe.append(dict(P=p,f=factor,share=share,L=arm,line=q,bend=6*q*arm/h**2,shear=1.5*q/h,um=1000*q*arm**3/(3*210000*h**3/12)))
dump('toe',toe)
