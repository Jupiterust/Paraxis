from common8 import *
from math import pi
# load transfer from bearing band to plate; audit one missing and low stiffness in nine
phi=np.radians(np.arange(10,360,40))
X=32*np.array([np.cos(phi),0*phi,np.sin(phi)]).T
G=np.vstack([np.tile(np.eye(3),9),np.hstack([np.cross(v,np.eye(3)).T for v in X])])
rows=[];ext=[]
for gap in [0,5,10,40]:
 for kt in [1e5,1e6,1e7]:
  z=split(.001*gap,kt,1,dx=.025)
  u=Rvec/np.maximum(R[:,None],1e-15)
  b=np.c_[F-u*z[:,:1],M+np.cross(e,4*F-u*z[:,1:2])]
  for stiff in [1,.5,0]:
   Pmax=np.zeros(len(F));ctrl=np.zeros(len(F),int)
   for j in (range(9)if stiff!=1 else [0]):
    w=np.ones(27);w[3*j:3*j+3]=stiff
    q=(b@np.linalg.inv((G*w)@G.T)@G)*w
    assert np.max(abs(q@G.T-b))<1e-6
    P9=(abs(q[:,1::3])+np.hypot(q[:,0::3],q[:,2::3])/.18).max(1)
    if stiff==1: assert max(abs(P9-z[:,4]))<1e-6
    ctrl[P9>Pmax]=j;Pmax=np.maximum(Pmax,P9)
   for cat in ('foot','Q1','450','challenge'):
    sel=[r['group']==cat for r in ids];ix=np.argmax(np.where(sel,Pmax,-1))
    a=dict(**ids[ix],gap=gap,kt=kt,stiff=stiff,hole=ctrl[ix] if stiff!=1 else -1,P=Pmax[ix],shoulder=max(z[sel,3]),tilt=max(abs(z[sel,2])),RB=max(z[sel,0]),pressure=max(z[sel,6]))
    rows.append(a)
    if kt==1e6 and cat=='challenge':print(gap,stiff,*[round(float(a[q]),3)for q in ('P','shoulder','tilt','RB','pressure')])
save8('nine.csv',rows)
