from audit16 import *
import itertools
rows=[];summary=[];minimum=[]
for kind,base in [('fixed',read('loaded')),('fit',read('fit16'))]:
 for r in base:
  if r['label']not in ['T','S','K4','K6']:continue
  # tilt between cap and shaft using first and last state. No radial reaction assumed.
  diam=[10.34,10.40,10.32]if r['label']=='T'else [10.34]
  for bore in diam:
   H=num(r,'theta');g=(bore-10.30)*500; strain=.0002
   drift=1000*max(5-1.10,abs(2.35-1.1))*math.tan(H)+5152.5*(1/math.cos(H)-1)
   B=g-5-5152.5*strain-1-drift
   # Measure center at t=1.1; transfer 2 and release 2. Δ radial runout after threading and fixturing not included
   cap=B-4
   rows.append(dict(kind=kind,bore=bore,label=r['label'],h=r.get('budget',r['h']),tag=r['tag'],key=r['key'],phase=r['phase'],theta=H,sign=r.get('sign',0),margin=cap,pin2=r['pin2'],pin5=r['pin5'],ret=r['ret'],p0=r['initial']))
for key in sorted(set((t['kind'],t['bore'],t['label'],t['h'])for t in rows)):
 k,b,v,h=key
 z=[t for t in rows if (t['kind'],t['bore'],t['label'],t['h'])==key]
 summary.append(dict(kind=k,bore=b,label=v,h=h,n=len(z),tilt=max(t['theta']for t in z),room=min(t['margin']for t in z),touch=sum(t['margin']<0 for t in z),pin=min(float(t['pin2'])for t in z),bad=sum(float(t['pin2'])<0 for t in z),outside=sum(float(t['ret'])<2000 or float(t['p0'])>3000 for t in z)))
save('bore',rows);save('screen',summary)
for hold,h in itertools.product([2,5,6],[.02,.05]):
 for side in ['L','R']:
  c=next(float(r['delta'])*400 for r in read('cal') if r['side']==side and r['label']=='T'and r['P0']=='2500' and r['edge']=='0'and float(r['lead'])==0 and r['n']=='48')
  req=(hold+2*(.5+.2+h*500/360))/(1-2*.1)
  d=max(0,req-c)
  minimum.append(dict(settle=hold,alpha=h,side=side,C=c,need=req,add=d,travel_2500=2.5*d,stored_mJ=.5*2.5**2*d))
save('threshold',minimum)
for t in summary:
 if t['kind']=='fit':print(t['label'],t['bore'],t['h'],round(t['room'],3),t['touch'],t['bad'],t['outside'])

