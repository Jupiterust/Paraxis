from ecc16 import *
from itertools import product
old=read('fit16.csv')
cat=list(cases())
results=[]
@lru_cache(None)
def initialRest(side,delta,h,angle,e,angleE):
 az=np.radians(angleE)
 return calc(side+'C',np.zeros(6),2500,210000,phase=angle,imposed=delta,settle=h*.001,offset=(e*np.cos(az),e*np.sin(az)))
for v,csp in [('T',0)]:
 for side in 'LR':
  sample=[(c,f)for c,f in cat if c['key'][0]==side]
  # worst nominal pin axis and worst thread pressure in each direction of assembly scatter
  for sign in [-1,1]:
   z=[r for r in old if r['label']==v and r['budget']==('2'if v=='T'else '5')and r['sign']==str(sign)and r['key'][0]==side]
   for r in z:
    criterion='full'
    c,F=next((c,f)for c,f in sample if c['tag']==r['tag']and c['key']==r['key'])
    h=float(r['h']);angle=float(r['phase']);delta=float(r['delta'])+.001*h
    init=calc(side+'C',np.zeros(6),2500,210000,imposed=delta,phase=angle,spring=csp)
    for e in [1,2]:
     for angleE in (range(0,360,30)if e else [0]):
      axis=np.radians(angleE)
      kw=dict(phase=angle,spring=csp,imposed=delta,settle=h*.001,offset=(e*np.cos(axis),e*np.sin(axis)))
      rest=initialRest(side,delta,h,angle,e,angleE)
      t=calc(c['key'],F,2500,210000,**kw)
      phi=(t['phi']+init['phi'])/1000+(t['cap']+init['cap'])*rot14
      z0=abs(t['zThr']-init['zThr'])*1000+1000*abs(t['P']-init['P'])*1.03/(E*A(*tip))+h
      q=np.radians(.02)+phi
      # transfer before pin remains 2 um; post-pin displacement e replaces 2 um.
      m=(14+802.5)*np.cos(q)-7600*np.sin(q)-802.5-e-2350*phi-z0-max(0,np.hypot(7,5+10/360)-9)
      if e==0:
       assert abs(t['peak']-float(r['peak']))<1e-5 and abs(m-2-float(r['pin2']))<1e-5
      results.append(dict(label=v,side=side,sign=sign,criterion=criterion,tag=c['tag'],key=c['key'],phase=angle,e=e,azimuth=angleE,P=rest['P'],pin=m,phi=phi,peak=t['peak'],minCap=t['capSign_um'],res=t['res']))
write('withdraw',results)
for v,e in product(['T'],[1,2]):
 z=[x for x in results if x['label']==v and x['e']==e]
 print(v,e,len(z),*(round(fn(x[k]for x in z),4)for k,fn in [('pin',min),('peak',max),('minCap',min),('P',min)]),sum(x['pin']<0 for x in z))


print(initialRest.cache_info())
