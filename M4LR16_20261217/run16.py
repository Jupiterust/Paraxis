from coupled16 import *
from itertools import product
samples=list(cases())
def model(v):return {'design':v} if v in 'TSNI' else {'design':'T','spring':float(v[1:])}
cal=[];cases16=[];summ=[];probes=[]
def load(c,F,init,v,h,angle,log=None,edge=0,lead=0,n=48):
 r=calc(c['key'],F,2500,210000,settle=h*.001,phase=angle,lead=lead,edge=edge,imposed=init['delta'],record=log,n=n,nr=6 if n==48 else 10,nt=n*3,**model(v))
 phi=(r['phi']+init['phi'])/1000+(r['cap']+init['cap'])*rot14
 z=abs(r['zThr']-init['zThr'])*1000+1000*abs(r['P']-init['P'])*1.03/(E*A(*tip))+h
 info=dict(**c,label=v,h=h,initial=init['P'],z=z,theta=phi,**r)
 for deg in [.02,.05]:
  a=np.radians(deg)+phi
  room=(14-7600*np.tan(a)-802.5*(1/np.cos(a)-1))*np.cos(a)
  residual=max(0,np.hypot(5+2,5+500*deg/360)-9)
  info['pin'+str(int(deg*100))]=room-residual-z-2350*phi-2
 return info
def stats(v,h,rows):
 def count(col):return len(set((r['tag'],r['key'])for r in rows if r[col]<0))
 return dict(label=v,h=h,minRet=min(r['ret']for r in rows),maxInitial=max(r['initial']for r in rows),
  rootLift=count('rootSign_um'),capLift=count('capSign_um'),minCap=min(r['capSign_um']for r in rows),
  lowPin=min(r['pin2']for r in rows),bad2=sum(r['pin2']<0 for r in rows),bad5=sum(r['pin5']<0 for r in rows),
  **{k:max(r[k]for r in rows)for k in ['peak','line','neck','rootPeak','capPeak','res','kin']})
@lru_cache(None)
def initial(v,side,p=2500,edge=0,lead=0,n=48):
 r=calc(side+'C',np.zeros(6),p,210000,edge=edge,lead=lead,n=n,nr=6 if n==48 else 10,nt=n*3,**model(v))
 cal.append(dict(label=v,side=side,**r))
 return r
def rest(v,side,delta):return calc(side+'C',np.zeros(6),2500,210000,imposed=delta,**model(v))
for v in ['T','I','S','N','K2','K4','K6']:
 for h in [2,5,6]:
  rows=[]
  for side in 'LR':
   first=initial(v,side)
   ret=rest(v,side,first['delta']-.001*h)['P']
   for c,F in samples:
    if c['key'][0]!=side:continue
    for ang in range(0,360,60):
     rec=f'trace_{v}_{c["tag"]}'if h==5 and c['key']=='LC' and c['tag']in ['RE','RS']and ang==240 else None
     rows.append(dict(ret=ret,**load(c,F,first,v,h,ang,rec)))
  cases16+=rows;summ.append(stats(v,h,rows))
 print('done',v,flush=True)
write('loaded',cases16);write('summary16',summ)
for v in ['T','S','K4']:
 c,F=next((c,F)for c,F in samples if c['tag']=='RE' and c['key']=='LC')
 for edge,lead,ang,n in product([0,1],[0,2,-2],range(0,360,30),[48,96]):
  init=initial(v,'L',2500,edge,lead,n)
  probes.append(load(c,F,init,v,5,ang,edge=edge,lead=lead,n=n))
write('probe',probes)
fit=[];summ2=[];retention=[]
for v,h in product(['T','S','K2','K4','K6'],[2,5]):
 rows=[]
 for side in 'LR':
  low,high=(initial(v,side,p)['delta']*1000 for p in [2000,3000])
  extra=1000*(initial(v,side,2600)['delta']-initial(v,side)['delta'])
  err=.5+.2+.02*500/360+extra
  target=(low+high+h)/2
  retention.append(dict(label=v,side=side,h=h,lo=low,hi=high,margin=(high-low-h)/2-err,err=err,target=target))
  for sign in [-1,1]:
   delta=.001*(target+sign*err);init=rest(v,side,delta)
   loss=h if sign<0 else 0
   ret=rest(v,side,delta-loss*.001)['P']
   for c,F in samples:
    if c['key'][0]!=side:continue
    for ang in range(0,360,60):
     rows.append(dict(budget=h,sign=sign,ret=ret,**load(c,F,init,v,loss,ang)))
 fit+=rows;summ2.append(stats(v,h,rows))
write('fit16',fit);write('fitSummary',summ2);write('retention',retention);write('cal',cal)
print('cache',initial.cache_info())

