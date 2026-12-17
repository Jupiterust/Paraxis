from joint17 import *
from itertools import product
from math import hypot, radians
cat=list(cases());cals=[]
@lru_cache(None)
def init(side,force,phase,edge=0,lead=0,n=48):
 t=calc(side+'C',np.zeros(6),force,210000,phase=phase,edge=edge,lead=lead,n=n,nr=6 if n==48 else 10,nt=3*n)
 cals.append(dict(side=side,**t))
 return t
@lru_cache(None)
def free(side,force,phase,edge,lead,n,h,angle,e,az):
 return model(side+'C',np.zeros(6),force,phase,edge,lead,n,h,angle,e,az)
def model(key,F,force,phase,edge,lead,n,h,angle,e,az,log=None):
 u=init(key[0],force,phase,edge,lead,n)
 return calc(key,F,force,210000,phase=phase-angle,edge=edge,lead=lead,imposed=u['delta'],settle=h*.001+angle*.5/360,
  offset=(e*np.cos(radians(az)),e*np.sin(radians(az))),n=n,nr=6 if n==48 else 10,nt=n*3,record=log)
def row(c,F,mode,force,h,angle,e,az,phase,edge=0,lead=0,n=48,log=None):
 pars=(force,phase,edge,lead,n,h,angle,e,az)
 v=init(c['key'][0],force,phase,edge,lead,n)
 a=free(c['key'][0],*pars)
 b=model(c['key'],F,*pars,log)
 phi=(v['phi']+b['phi'])*.001+(v['cap']+b['cap'])*rot14
 retreat=h+angle*500/360
 drift=retreat+1000*(abs(v['zThr']-b['zThr'])+abs(v['P']-b['P'])*1.03/(E*A(*tip)))
 def slot(deg):
  # alpha = phase difference from paired transverse datum, slot see rectangular core
  q=radians(deg)+phi
  return (34-802.5*(1/np.cos(q)-1)-drift-2.35e3*phi-7600*np.tan(phi)-5-deg*500/360,
          190+34-802.5*(1/np.cos(q)-1)-e-7-7600*np.tan(q))
 def inside(deg):
  q=radians(deg)+phi
  return 34-802.5*(1/np.cos(q)-1)-hypot(max(0,7600*np.tan(q)+e+7-190),drift+2350*phi+7600*np.tan(phi)+5+deg*500/360)
 # W axial and radial allowances based on sheet and clip dimensions
 return dict(**c,mode=mode,h=h,back=angle,e=e,az=az,clock=phase,ret=a['P'],theta=phi,drift=drift,
     S1=inside(1),S15=inside(1.5),S2=inside(2.),W=50-15-drift-6400*np.tan(phi),
     guide=20-5-5152.5*(.0002+1/np.cos(phi)-1)-1-3900*np.tan(phi)-e-2,**b)
if __name__=='__main__':
 rows=[];probes=[];test=[]
 for mode,force,h,turn in [('upper',2930,0,0),('asSet',2730,2,0),('gap',2730,2,.615),('limit',2730,2,.966),('full',2730,2,1.892),('settle5',2730,5,0),('slot',2730,2,2)]:
  for c,F in cat:
   for clock in range(0,360,60):
    for e,az in [(0,0),(4,0),(4,90),(4,180),(4,270)]:
     log=f'new_{mode}' if clock==240 and c['tag']=='RE'and c['key']=='LC'and e==4 and az==0 else None
     rows.append(row(c,F,mode,force,h,turn,e,az,clock,log=log))
  print(mode,len(rows),flush=True)
 write('cases17',rows)
 c,F=next((c,F)for c,F in cat if c['tag']=='RE'and c['key']=='LC')
 for clock,lead,edge,e in product(range(0,360,30),[0,2,-2],[0,1],[0,4]):
  probes.append(row(c,F,'profile',2930,0,0,e,0,clock,edge,lead))
 for edge in [0,1]:
  r=max((v for v in probes if v['edge']==edge),key=lambda v:v['peak'])
  for n in [48,96,192]:
   test.append(row(c,F,'mesh',2930,0,0,r['e'],0,r['clock'],edge,r['lead'],n,f'check_{edge}_{n}'))
 write('probe17',probes);write('mesh17',test);write('initial',cals)
 print('init',init.cache_info(),'free',free.cache_info())

