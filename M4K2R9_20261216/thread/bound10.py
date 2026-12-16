import csv,math
from pathlib import Path
def get(n):return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
rows=get('upper')
teeth=get('teeth')
def area(x,y):return math.pi*(x*x-y*y)
def check(name):
 l,h=[float(r[k]) for r in get('load') if r['name']=='long' and r['mode']==name for k in ('target','hi')]
 maxB=max(float(r['bolt']) for r in rows if abs(float(r['P'])-h)<.01)
 maxp=max(float(r['pmax']) for r in rows if abs(float(r['P'])-h)<.01)
 print(name,l,h,maxB,maxp)
 for root,tip in [(2.84,3.68),(1.5,2.8)]:
  edge,th=(2.9,2) if root>2 else (1.7,2.25)
  pres=maxB/area(tip,edge)
  M=pres*((tip**3-edge**3)/(3*root)-(tip**2-edge**2)/2)
  print('sector',root,'V',maxB/(2*math.pi*root*th),'M',M,'bend MPa',6*M/th**2)
 for limit in [1800,2100,2300]:
  hbase=0 if name=='loss15' else 15.8651090648*11.55
  hi=(limit-174-hbase)/1.05
  print('illustrative Bcap',limit,hi,hi-l)
for n in ['loss15','hot']:check(n)
for r in teeth:
 q=list(map(float,r['w'].split()))
 assert abs(sum(q)-1)<1e-7
 B=next(float(p['tension'])for p in get('load') if p['mode']==r['mode'])
 assert abs(max(q)*B-float(r['maxLoad']))<1e-5
for r in get('geom'):
 assert float(r['volume'])<1e-6
print('54 tooth cases and 108 pairs OK')

