from pilots8 import *
import math
rows=readcsv('pilot.csv')
X=np.r_[0.,np.arange(1,28),27.48]
cf=np.array([.05*sum((L-x)*np.maximum(t-x,0)/EI) for t in X])
out=[]
for tag,gap,dev,bearing,mode in [('ideal',0,0,20000,0),('nom',.04,0,20000,0),('alt',.04,.02,20000,1),('single',.04,.02,20000,2),('soft',.04,.02,5000,2),('tight',.02,.01,20000,2),('loose',.06,.02,20000,2)]:
 ks=1/(flex+1/bearing)
 off=t*(dev*np.array([(-1)**j if mode==1 else (1 if j==0 else -1)for j in range(6)]))[:,None]
 p=[v for v in rows if v['tag']==tag]
 u=np.array([[float(v['dx']),float(v['dz']),math.radians(float(v['deg']))*53]for v in p])
 V=(u@B.T).reshape(-1,6,2)
 w=V-off;Q=ks*w*np.maximum(0,1-gap/np.maximum(np.linalg.norm(w,axis=2,keepdims=True),1.e-15))
 assert np.max(abs(Q.reshape(-1,12)@B-W0))<1e-6
 z=np.linalg.norm(Q,axis=2)
 T=np.radians([15,135,255])
 J=np.c_[np.sin(T),-np.cos(T)]
 delta=u[:,None,:2]+u[:,None,2:]*(50.8/53)*J
 for frac in (0,.25,.5,.75,1):
  gapd=np.linalg.norm(cf[:,None,None,None]*Q-V*frac,axis=3).max(axis=(0,2))
  shear=np.max(abs((delta*J).sum(2)),axis=1)*(1-frac)
  hr=np.linalg.norm(V,axis=2).max(1)
  # Frictionless lateral reaction in pilot plane. Arm deflection from displacement field
  for c0 in ['foot','challenge','Q1','450']:
   i=np.array([r['group']==c0 for r in ids])
   a=dict(tag=tag,group=c0,fraction=frac,shaft=gapd[i].max(),tab=shear[i].max(),shift=hr[i].max(),passes=sum(i&(gapd<=.1)&(shear<=.05)),total=sum(i))
   out.append(a)
   if c0=='challenge'and frac in (0.5,.75,1):print(tag,frac,*[round(x,5) for x in list(a.values())[3:]])
save8('drift.csv',out)
