from pilots8 import *
# Y=-33 reference at rear pilot centre. positive slope along -Y, shoulder spring moment at Y=-32.1 only.
at=x<27.6;slope=.05*((L-x[at])/EI[at]).sum();c=.05*(1/EI[at]).sum();loc=53*np.c_[np.cos(ang),np.sin(ang)]
h=M+32.5*np.cross(e,F)
H=np.c_[h[:,2],-h[:,0]]
T=F[:,[0,2]]
area=math.pi*(ro**2-ri**2)
kn=1/(.05*sum(1/area[x<27.6])/69000)
Aend=math.pi*(16-3.44**2);kern=(16+3.44**2)/16
print(c,kn,Aend,kern)
data=[];sums=[];audit=[]
for tag,gap,dev in [('nom',.04,0),('single',.04,.02),('tight',.02,.01)]:
 for k in (0,1e5,5e5,2e6,1e9):
  kr=k/(1+k*c);beta=kr*slope
  fp=flex-beta*slope
  ks=1/(fp+1/20000)
  off=t*(dev*np.array([1,-1,-1,-1,-1,-1]))[:,None]
  u,Q=solve(ks,gap,off,np.ones(6))
  P0=(H+beta*T)/(3*53**2*kn+6*kr)
  N=kn*P0@loc.T+F[:,1:2]/6
  m=kr*P0[:,None,:]-beta*Q
  assert np.max(abs(N@loc+m.sum(1)-H))<1e-5 and np.max(abs(N.sum(1)-F[:,1]))<1e-6
  # bending moment translated back toward root
  S=np.linalg.norm(Q,axis=2)
  proj=np.linalg.norm((L*Q+m),axis=2)
  rotation=slope*Q+c*m
  assert np.max(abs(m-k*(P0[:,None,:]-rotation)))<1e-4
  rfront=flex*Q+slope*m
  def stress(r,y):
   return abs(N)/(math.pi*(r*r-2.9**2))+np.linalg.norm((L-y)*Q+m,axis=2)*4*r/math.pi/(r**4-2.9**4)
  tipM=np.linalg.norm(m,axis=2);lift=abs(N)+tipM/kern
  pressure=S/6.8/1.8
  # rear plate locked shell; angular play of shell not credited
  U=u[:,:2]+beta*P0
  z=U[:,None,:]+u[:,2:,None]*t
  # exact endpoint samples along midpoint discretized beam in front reference
  worst=np.zeros(len(S))
  before=np.zeros(len(S));partial=np.zeros(len(S))
  th=np.radians([15,135,255]);dire=np.c_[np.sin(th),-np.cos(th)]
  delta=(U+.9*P0)[:,None,:]+u[:,2:,None]*(50.8/53)*dire
  tab=np.max(abs((delta*dire).sum(2)),axis=1)
  # example shell fraction 0.7. tx residual measured to front fixed plane
  for y in np.r_[0,1,3,4.5,6,9,12,15,18,21,24,26,27.48]:
   b=.05*np.maximum(0,y-x)/EI
   w=(b@(L-x))*Q+b.sum()*m
   dist=np.linalg.norm(w-z+(L-y)*P0[:,None,:],axis=2)
   worst=np.maximum(worst,dist.max(1))
   partial=np.maximum(partial,np.linalg.norm(w-.70*(z-(L-y)*P0[:,None,:]),axis=2).max(1))
   if y<=6:before=np.maximum(before,dist.max(1))
  for i,v in enumerate(ids):
   j=lift[i].argmax()
   data.append(dict(**v,tag=tag,K=k,lift=lift[i,j],hole=j,axial=N[i,j],moment=tipM[i,j],peak=S[i].max(),pinP=pressure[i].max(),root=0,neck=0,relative=worst[i],partial=partial[i],tab=.30*tab[i],nose=before[i],rotation=1000*np.linalg.norm(P0[i]-rotation[i],axis=1).max(),bend=proj[i].max()))
  st=stress(4.4,0);st2=stress(4,6)
  for i,d in enumerate(data[-len(ids):]):d.update(root=st[i].max(),neck=st2[i].max())
  for g0 in ('foot','challenge','Q1','450'):
   sel=[r for r in data[-len(ids):]if r['group']==g0]
   a=dict(tag=tag,group=g0,K=k,**{q:max(v[q]for v in sel) for q in ['peak','pinP','root','neck','lift','relative','rotation','bend','partial','tab','nose']})
   sums.append(a)
   for key in ['lift','peak','relative','neck']:
    h0=max(sel,key=lambda r:r[key]);ii=ids.index({q:h0[q] for q in ids[0]})
    for j in range(6):
     audit.append(dict(tag=tag,K=k,group=g0,mode=key,idx=ii,j=j,Fx=Q[ii,j,0],Fz=Q[ii,j,1],Fy=N[ii,j],Mx=m[ii,j,0],Mz=m[ii,j,1],xx=z[ii,j,0],zz=z[ii,j,1],s1=P0[ii,0],s2=P0[ii,1],ox=off[j,0],oz=off[j,1]))
   if g0=='challenge':print(tag,k,*[round(float(q),4)for q in list(a.values())[3:]])
save8('seat_stiffness.csv',data);save8('seat_summary.csv',sums)

save8('seat_witness.csv',audit)
