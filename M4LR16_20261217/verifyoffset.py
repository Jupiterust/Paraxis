from audit16 import read,save,num
from ecc16 import calc,cases
import numpy as np
allr=read('withdraw');fit=read('fit16');rows=[]
sample=list(cases())
for e in (1,2):
 a=min((r for r in allr if num(r,'e')==e),key=lambda t:num(t,'pin'))
 t,=[r for r in fit if r['label']=='T' and r['budget']=='2' and all(num(a,k)==num(r,k) for k in ('sign','phase'))and all(a[k]==r[k]for k in ('tag','key'))]
 c,F=next((c,f)for c,f in sample if t['key']==c['key']and t['tag']==c['tag'])
 az=np.radians(num(a,'azimuth'))
 d=num(t,'delta');h=num(t,'h')*.001
 for n in (48,96,192):
  def model(F,delta,off,name=None):
   return calc(t['key'],F,2500,210000,n=n,nt=n*3,nr={48:6,96:8,192:12}[n],phase=num(t,'phase'),imposed=delta,offset=off,record=name)
  init=model(F*0,d+h,(0,0))
  name=f'offset_{e}_{n}'
  off=e*np.array([np.cos(az),np.sin(az)])
  load=model(F,d,off,name)
  with np.load(name+'.npz')as u:
   X=u['Y'][:,0]+1j*u['Y'][:,1]
   W=X-.001*(off[0]+1j*off[1])
   extra=(abs(W)-abs(X))/np.sqrt(3)+.5*np.angle(W/X)/(2*np.pi)
   H=(u['j'][:,None]>=[1,2]).astype(float)
   y=u['Y'];P=u['P'];q=u['pt']*u['dA']
   law=np.max(abs(u['pt']-50000*np.maximum(0,u['z'][2]+y@u['chi']-H@u['shrink']-extra)))
   eq=np.max(abs(np.r_[q.sum()-P,q@y-(u['pc']*u['dc'])@u['yc'],H.T@q-u['shrink']/u['D']]))
   assert eq<2e-6 and law<1e-7
  angle=(init['phi']+load['phi'])/1000+(init['cap']+load['cap'])*96/(np.pi*210000*(10.3**4-7**4))
  theta=np.radians(.02)+angle
  drift=h+abs(load['zThr']-init['zThr'])+4*abs(load['P']-init['P'])*1.03/(np.pi*210000*(10.3**2-7**2))
  reserve=816.5*np.cos(theta)-7600*np.sin(theta)-802.5-2350*angle-drift*1e3-e-max(0,np.hypot(7,5+10/360)-9)
  if n==48:assert abs(reserve-num(a,'pin'))<1e-6
  rows.append(dict(file=name+'.npz',e=e,n=n,sign=t['sign'],tag=t['tag'],key=t['key'],phase=t['phase'],az=a['azimuth'],m=reserve,peak=load['peak'],eq=eq,law=law))
save('verifyoffset',rows)
