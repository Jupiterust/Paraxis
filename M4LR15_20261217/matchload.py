from end15 import *
import beam14 as pin
from itertools import product
from functools import lru_cache
rows=[];states=[];summary=[]
@lru_cache(None)
def at(side,et,p):
 return calc(side+'C',np.zeros(6),p,et)
loads=list(cases())
for et,h,deg in product([210000,110000],[2,5],[.02,.05]):
 for error in [-1,1]:
  loss=h if error<0 else 0
  for side in 'LR':
   low=at(side,et,2000)['delta']*1e3;high=at(side,et,3000)['delta']*1e3
   target=.5*(high+low+h)
   extra=max(at(side,et,p+100)['delta']-at(side,et,p)['delta']for p in [2000,2900])*1000
   err=.5+.2+deg*500/360+extra
   closure=(target+error*err)*.001
   trial=dict(side=side,Et=et,h=h,deg=deg,error=error,target=target,extra=extra,spanReserve=(high-low-h)/2-err,loss=loss,closure=closure)
   def state(h):return calc(side+'C',np.zeros(6),2500,et,imposed=closure,settle=.001*h)
   p0=state(0)
   pl=state(loss)if loss else p0
   states.append(dict(**trial,p0=p0['P'],ps=pl['P']))
   for c,F in loads:
    if c['key'][0]!=side:continue
    for ang in range(0,360,60):
     t=calc(c['key'],F,2500,et,imposed=closure,settle=.001*loss,phase=ang)
     z=1000*(abs(t['zThr']-p0['zThr'])+abs(t['P']-p0['P'])*1.03/(E*A(*tip)))+loss
     phi=(t['phi']+p0['phi'])/1000+(t['cap']+p0['cap'])*rot14
     q=np.radians(deg)+phi
     s=1/np.cos(q)
     budget=14-7600*np.tan(q)-802.5*(s-1)
     e=np.hypot(5,5+deg*500/360)
     left=budget-(max(0.,e-9)+z+2300*phi)*s
     extraY=9+budget/s-z-2300*phi
     allow=np.sqrt(max(extraY**2-(5+deg*500/360)**2,0))-5 if extraY>=9 else None
     rows.append(dict(**trial,**c,angle=ang,p0=p0['P'],ps=pl['P'],under=t['P'],pin=left,additionalY=allow,root=t['rootSign_um'],cap=t['capSign_um'],peak=t['peak'],line=t['line'],res=t['res']))
 v=rows[-288:]
 summary.append(dict(Et=et,h=h,deg=deg,minP=min(r['ps']for r in v),maxP=max(r['p0']for r in v),minFit=min(r['pin']for r in v),noGuarantee=sum(r['pin']<0 for r in v),minY=min(r['additionalY']if r['additionalY']is not None else -1 for r in v),minCap=min(r['cap']for r in v),rootLift=len(set((r['key'],r['tag'])for r in v if r['root']<0)),peak=max(r['peak']for r in v),line=max(r['line']for r in v)))
write('reinstall',rows);write('states',states);write('matchSummary',summary)
# Linear energy challenge. Stored energy for fixed aligned clamp at zero transversal load.
stat=pin.solve()
k=pin.F/(stat['withdraw']-.035)
o=[]
for et,side,p,fraction in product([210000,110000,75000],'LR',[2500,3000],[0,.01,.05]):
 U=.5*p*at(side,et,p)['delta']
 pe=pin.F+np.sqrt(pin.F**2+2*k*(pin.F*.035+fraction*U))
 t=pin.solve(P=pe)
 err=t['U']-pin.F*t['withdraw']-fraction*U
 assert abs(err)<1e-7
 o.append(dict(Et=et,side=side,p=p,fraction=fraction,U=U,pe=pe,bend=t['bend'],err=err))
write('energy',o)
print(len(at.cache_info().__str__()),at.cache_info())
