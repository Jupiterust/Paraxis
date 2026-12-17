from beam17 import *
import beam16,math
from itertools import product
def table(k):return list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
cals=table('initial')
U=max(.5*float(t['delta'])*float(t['P0'])for t in cals if t['edge']=='0'and t['lead']=='0')
merit=[];zones=[]
for tag,model,free in [('T',beam16,.035),('S',__import__('beam17'),.055)]:
 for K in [10000.,50000.,200000.]:
  for tilt in [0,.001,.004,-.004]:
   tr=[]
   v=model.solve(tilt=tilt,K=K,trace=tr)
   zones.extend(dict(tag=tag,**t)for t in tr)
   merit.append(dict(tag=tag,mode='static',travel=free,eta=0,U0=U,err=0,**v))
   if tilt:continue
   k=F/(v['withdraw']-free)
   for gap,eta in product([free,free+.010,free*2],[0,.05]):
    P=F+sqrt(F**2+2*k*(gap*F+eta*U))
    a=model.solve(K=K,P=P)
    err=a['U']-eta*U-F*(gap+a['withdraw']-free)
    assert abs(err)<1e-7
    merit.append(dict(tag=tag,mode='catch',travel=gap,eta=eta,U0=U,err=err,**a))
write('pin',merit);write('zones',zones)
lookup=next(r for r in table('lock/catch')if float(r['kRatio'])==1)
v=table('cases17')
tilt=max(float(t['theta'])for t in v)
drift=max(float(t['drift'])+6400*math.tan(float(t['theta']))for t in v)
worst=100+drift
out=[]
for K,frac,gap in product([.25,1,4],[0,.05],[80,worst]):
 k=K*float(lookup['k_N_mm'])
 P=F+sqrt(F**2+2*k*(F*gap*.001+U*frac))
 out.append(dict(K=K,eta=frac,g=gap,F=P,U0=U,lip=P/float(lookup['bear_mm2']),quarter=4*P/float(lookup['bear_mm2']),shear=P/float(lookup['shear_mm2'])))
write('clip',out)
theta=math.degrees(math.asin(.0451/4.95)+math.asin(.0451/6.10))
maxoff=2+4+2350*math.tan(tilt)
room=math.degrees(asin(15/5155)+asin((15-maxoff)/6220))
print('all cases',drift,tilt,maxoff,theta,room)
tab=[]
for phase in [0,.02,.1,.12,.14,.16,.2,.25,.3,.5,1]:
 for h in [2,5]:
  for side in 'LR':
   C=min(float(r['delta'])*1e6/float(r['P0'])for r in cals if r['side']==side and r['edge']=='0'and r['lead']=='0')
   # direct measured pre-clamp 2.83 +/-0.1, test extra 0.01kN eccentricity penalty
   low=2.73-(h+(theta+phase)*500/360)/C-.01
   tab.append(dict(phase=phase,h=h,side=side,clockMargin=room-phase,stop=theta+phase,low=low,allow=(2.73-.01-2)*C-h-(theta+phase)*500/360,C=C))
write('clockLimit',tab)
for t in merit:
 if t['K']==50000 and t['tilt']==0 and t['eta']==0:print(t['tag'],t['mode'],t['travel'],t['P'],t['bend'])


