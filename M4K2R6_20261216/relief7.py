from load7 import *
# reduce shear in the clamped columns by explicit path near the front plane.
# reaction diverted must also carry moment to the chassis. no capacity credited in P7A.
rows=[]
for a in [0,.5,1]:
 for f0 in [0,.25,.5,.75,1]:
  # remaining shear resultant plane at -4.5-aL, bypass at -4.5. axial couples solve residual exactly.
  L=27.6
  Q=group(F,M+(4+(1-f0)*a*L)*np.cross(e,F),6,53,0)
  V=Q.copy();V[:,:,1]=0;D=V*f0;B=Q-D
  ang=np.radians(np.arange(0,360,60));X=53*np.array([np.cos(ang),0*ang,np.sin(ang)]).T
  assert np.max(abs(np.cross(X-4*e,D).sum(1)+np.cross(X-(4+a*L)*e,B).sum(1)-M))<1e-6
  assert np.max(abs((D+B).sum(1)-F))<1e-6
  H=np.linalg.norm(B[:,:,[0,2]],axis=2)
  U=np.linalg.norm(D,axis=2)
  lift=abs(Q[:,:,1])+H*L*max(a,1-a)/1.525625
  ps=lift+H/.18
  for cat in ('foot','Q1','450','challenge'):
   sel=[r['group']==cat for r in ids]
   rows.append(dict(group=cat,a=a,divert=f0,remaining_N=ps[sel].max(),lift_N=lift[sel].max(),lateral_N=U[sel].max(),bypass_Nmm=U[sel].max()*L))
   if cat=='challenge':print(a,f0,np.round(list(rows[-1].values())[3:],1))
save7('relief.csv',rows)
