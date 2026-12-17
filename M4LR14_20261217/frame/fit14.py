from wing14 import *
from math import *
fit=[]
# reference at ear exit plane; tilt relative to key and shoe normal.
for shift,pitch,theta in product([.025,.030],[0,.003,.005,.010,.015],[0,1,1.5,2,3,5]):
 a=.001*theta
 drift=shift+pitch/2
 # far faces, nominal heights plus individual tolerances and far face obliquity
 high=.275+.925/cos(a)+2.255*tan(a)
 shoe=4.585/2-2.255/cos(a)-drift-.255*tan(a)
 key=3.865/2-1.895/cos(a)-drift-high*tan(a)
 lower=max(.275+2.255*tan(a),.255+.020+.010)
 upper=.265+.915/cos(a)-2.255*tan(a)-.885
 fit.append(dict(shift=shift,pitch=pitch,theta_mrad=theta,high=high,shoe=shoe,key=key,lower=lower,upper=upper,axial=upper-lower,reserve005=int(min(shoe,key,upper-lower)>=.005-1e-10)))
 if shift==.03 and (pitch,theta) in [(.005,0),(.005,2),(.015,2),(.003,1),(.003,5),(.003,2)]: print(fit[-1])
write("fit",fit)
def vm(b,t,L):return T/b*hypot(6*L/t**2,sqrt(6.75)/t)
bend=[]
for t,b,L in product([.875,.840,.835,.830],[.6,.3,1.2],[.5475,.6975,.8575]):
 bend.append(dict(thick=t,b=b,L=L,T=T,vm=vm(b,t,L)))
 if b==.6:print(bend[-1])
write('bend',bend)
sweep=[]
for style,band in [('R13','end'),('R14','end'),('R13','window'),('R14','window')]:
 for a,dx,q in product([.61,.62,.63],[.0265,.0315,.0525],[-2.,0.,2.]):
  r,_=solve(style,band,0,2e5,1e4,q,2048,a=a,dx=dx)
  sweep.append(r)
write('registered',sweep)
rel=[]
for depth,move,k,K,q in product([.001,.005,.010,.035,.040],[0,.43],[5e4,2e5],[2e3,1e4],[-5.,5.,15.]):
 r,_=solve('R14','window',move,k,K,q,2048,depth=depth)
 rel.append(r)
write("relief",rel)
rows=list(csv.DictReader(open('balance.csv')))
for i in [54,216]:
 a=rows[i:i+54]
 print(i,{k:max(float(t[k]) for t in a) for k in ['A_peak','B_peak','reliefPeak','approachBound']})
 for k in ("A_peak","B_peak"):
  delta=[float(t[k])-float(u[k]) for t,u in zip(a,rows[i-54:i])]
  print(k,sum(x>0 for x in delta),min(delta),max(delta));t=a[delta.index(max(delta))];print([t[k] for k in ['withdrawal','k','K','q_mrad','A_peak','B_peak']])
