from joint17 import *
from itertools import product
from hashlib import sha256
from time import perf_counter
from math import radians,cos,sin,tan
base=Path('E:/Paraxis/M4LR17_20261217')
for l in (base/'SHA256.txt').read_text().splitlines():
 h,file=l.split('  ',1)
 if file in ('joint17.py','cases17.csv','summary.csv'):
  assert sha256((base/file).read_bytes()).hexdigest().upper()==h
cat=list(cases())
assert len(cat)==24
ini=[];free=[];rows=[]
configs=[('R',210000,0),('M',110000,0),('L',70000,0),('A',210000,4),('B',210000,7)]
modes=[('high',2930,0,0),('seat',2730,2,.90),('loss',2730,5,.90),('trim',2750,0,0),('low',2550,5,.90)]
@lru_cache(None)
def initial(side,typ,Et,S,p,angle):
 r=calc(side+'C',np.zeros(6),p,Et,phase=angle,spring=S)
 ini.append(dict(side=side,typ=typ,extra=S,C=r['delta']*1e6/p,U=.5*p*r['delta'],**r))
 return r
@lru_cache(None)
def rest(side,typ,Et,S,mode,p,h,b,angle,az):
 z=initial(side,typ,Et,S,p,angle)
 opt=dict(spring=S,phase=angle-b,imposed=z['delta'],settle=.001*h+b*.5/360,offset=(4*cos(radians(az)),4*sin(radians(az))))
 log=f'free_{typ}'if side=='L'and mode=='loss'and angle==240 and az==0 else None
 a=calc(side+'C',np.zeros(6),p,Et,record=log,**opt)
 free.append(dict(side=side,typ=typ,mode=mode,h=h,back=b,clock=angle,az=az,**a))
 return a['P'],opt
if __name__=='__main__':
 start=perf_counter()
 for typ,Et,S in configs:
  for mode,p,h,b in modes:
   for (c,F),angle,az in product(cat,range(0,360,60),range(0,360,90)):
    log=f'load_{typ}'if mode=='loss'and angle==240 and az==0 and c['key']=='LC' and c['tag']=='RE' else None
    side=c['key'][0]
    z=initial(side,typ,Et,S,p,angle)
    a,opt=rest(side,typ,Et,S,mode,p,h,b,angle,az)
    u=calc(c['key'],F,p,Et,record=log,**opt)
    phi=(z['phi']+u['phi'])*.001+(z['cap']+u['cap'])*rot14
    guide=20-5-5152.5*(.0002+1/cos(phi)-1)-1-3900*tan(phi)-4-2
    dr=h+b*500/360+1000*(abs(z['zThr']-u['zThr'])+abs(z['P']-u['P'])*1.03/(E*A(*tip)))+6400*tan(phi)
    rows.append(dict(**c,typ=typ,extra=S,mode=mode,h=h,back=b,az=az,clock=angle,ret=a,theta=phi,guide=guide,dr=dr,**u))
   print(typ,mode,len(rows),perf_counter()-start,flush=True)
  write('loaded',rows);write('init',ini);write('free',free)
 print('done',len(rows),len(ini),len(free))
