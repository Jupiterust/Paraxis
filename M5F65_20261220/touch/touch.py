"""Offline right sole model. Run with python -B -X utf8 touch.py"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='1'
import numpy as np, csv, hashlib
from pathlib import Path
R=Path('E:/Paraxis')
L=R/'M5F64_20261220/lift'
def save(name,rows):
 with open(name+'.csv','w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def H(t):
 t=np.clip(t,0,1);return t**3*(10+t*(6*t-15))
inputs=[L/s for s in 'servo324.csv right300.npz REPORT.md servo.py contact.py'.split()]+[L.parent/'REPORT.md',R/'M5F63_20261220/lift/REPORT.md']
save('inputs',[dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())for p in inputs])
Z=np.load(L/'right300.npz')
X=Z['Pxy'];a=Z['area'];w=a/a.sum();C=w@X
D=np.c_[np.ones(len(X)),(X-C)/[90,50]]
F=Z['F'];q=Z['compression_times_K'];target=F@D
P=np.linalg.pinv(D);Q=q@P.T
assert abs(Q@D.T-q).max()<1e-11
def world(v):return np.stack([v[...,0],C[1]*v[...,0]+50*v[...,2],-C[0]*v[...,0]-90*v[...,1]],axis=-1)
def plant(p):
 return np.maximum(p@D.T,0)*w
def mat(mask):return np.linalg.inv((D.T*(w*mask))@D)
G=np.array([mat(f>0 if i else w>0) for i,f in enumerate(F)])
base=list(csv.DictReader(open(L/'servo324.csv')))
def col(s):return np.array([float(b[s])for b in base])
K,r,h,b,d,g=[col(s)for s in ('K','ratio','slope','bias','delay','gain')]
d=d.astype(int);n=len(K);I=np.arange(n)
def terrain(h,b):
 sx=1000*np.tan(np.radians(h));return np.c_[b+(C[0]-115)*sx,sx*90,np.zeros(n)]
def baseline():
 corr=np.zeros((n,3));e=[];updates=[];du=[]
 for j,plane in enumerate(q):
  load=r[:,None]*w*np.maximum(0,plane+K[:,None]*(terrain(h,b)@D.T)+corr@D.T)
  err=(load-F[j])@D;e.append(err)
  updates.append(g[:,None]*(err@G[j]))
  step=np.array(updates[-7:])[-1-np.minimum(j,d),I]
  step[j<d]=0
  corr-=step/np.maximum(1,np.max(abs(step@D.T),axis=1)/(K*5))[:,None]
  du.append(np.max(abs(corr@D.T),axis=1)/K)
 E=world(np.array(e));A=E[:,:,0]+target[:,0,None]
 metrics=[A[0],A.max(0),abs(np.diff(A,axis=0)).max(0),A[-1],E[-1,:,1],E[-1,:,2],*abs(E).max(0).T,np.max(du,axis=0)]
 labels='N_init N_peak max_dN N_end mx_end my_end peak_dN peak_dMx peak_dMy corr_peak'.split()
 check=np.max(abs(np.array(metrics)-np.array([col(t)for t in labels])),axis=1)
 print('replay',check);assert check.max()<1e-7
 save('replay',[dict(field=t,max_abs_diff=c) for t,c in zip(labels,check)])
baseline()
# Column compression is identical across y in the vertical scan. Keep first moments.
xx,ix=np.unique(X[:,0],return_inverse=True)
W=np.array([(w[ix==i]@D[ix==i])for i in range(len(xx))])
T=np.c_[np.ones(len(xx)),(xx-C[0])/90]
# Inverse measurement maps, one per possible populated interval.
masks=np.unique(np.array([side*xx>=threshold for side in [-1,1]for threshold in (side*xx)if sum(side*xx>=threshold)>=2]),axis=0)
maps=np.array([(T.T*(W[:,0]*mask))@T for mask in masks])
inv=np.linalg.inv(maps)
def fit(obs):
 # Determine the active columns from delayed moments alone.
 coeff=obs[:,:2]@inv
 predicted=np.maximum(coeff@T.T,0)@W
 loss=np.linalg.norm(predicted-obs,axis=2)
 j=np.argmin(loss,axis=0)
 return maps[j],loss[j,I]
def read(obs,lsb):
 return obs if lsb==0 else np.round(obs/lsb)*lsb
def scan(h,b,lsb,shift):
 # 50 fast intervals, then 0.01 um per tick to -10, dwell to timeout.
 z=np.r_[75-57*H(np.arange(51)/50),18-.01*np.arange(1,2801),np.full(20,-10.)]
 allobs=[]
 for j in range(0,n,27):
  S=slice(j,j+27)
  ground=terrain(h,b)[S,:2]@T.T
  allobs.append((np.maximum(ground[:,None,:]-z[None,:,None],0)@W)*(K*r)[S,None,None])
 obs=np.concatenate(allobs)
 A=obs[:,:,0];M=read(obs,lsb).copy();M[:,:,0]+=shift
 sig=M[:,:,0]>=.04
 t=sig.argmax(1);found=sig.any(1)
 t=np.where(found,t,len(z)-15)
 br=t+d+2
 held=br+d
 use=np.where(found,held,len(z)-1)
 pre=np.where(np.arange(len(z))<=br[:,None],A,0)
 reason=np.select([~found,t<=50,br>=2850,M[I,br,0]>=.19],['timeout','fast_trip','stroke','probe_trip'],default='go')
 # Trigger sample and settled sample. Coefficients are in N before area weighting.
 p1,l1=fit(M[I,t]);p2,l2=fit(M[I,br])
 # Joint LS for shared slope and the indentation change times K.
 left=np.concatenate((p1,p2),axis=1)
 system=np.concatenate((left,np.concatenate((np.zeros_like(p1[:,:,:1]),p2[:,:,:1]),axis=1)),axis=2)
 rhs=np.column_stack((M[I,t,:2],M[I,br,:2]))
 solution=(np.linalg.pinv(system)@rhs[:,:,None])[:,:,0]
 kh=solution[:,2]/np.maximum(1e-10,z[t]-z[br])
 p2=solution[:,:2].copy();p2[:,0]+=solution[:,2]
 safe=np.where(kh>0,kh,K)
 ah=np.c_[p2[:,0]/safe+z[br],p2[:,1]/safe,np.zeros(n)]
 pred=np.maximum((ah[:,:2]@T.T-z[t,None]),0)@W*kh[:,None]
 bad=(kh<.8*K)|(kh>1.2*K)|(abs(ah[:,1])>16.5)|(abs(ah[:,0]-ah[:,1]*(C[0]-115)/90)>1.5)|(np.max(abs(pred-M[I,t]),1)>max(2*lsb,1e-8))|(np.maximum(l1,l2)>max(2*lsb,1e-8))
 reason[(reason=='go')&bad]='estimate'
 return z,obs,t,br,use,reason,safe,ah,pre.max(1),np.max(abs(np.diff(A,axis=1))*(np.arange(1,len(z))<=br[:,None]),axis=1)
rows=[];summaries=[]
def run(name,h,b,lsb,record=False,shift=0):
 z,obs,t,br,use,reason,kh,ah,pre,dp=scan(h,b,lsb,shift)
 ground=terrain(h,b)
 cmd=np.c_[-z[br],np.zeros((n,2))]
 active=reason=='go'
 kh=np.where(active,kh,K)
 ah[~active]=0
 start=cmd.copy()
 bias=np.array([.04,0,0])
 flat=bias/kh[:,None]-ah
 N=100
 # Gradually level, keeping a small distributed preload, then move the CoP.
 commands=[];loads=[];us=[];press=[];comp=[];errs=[];steps=[];acc=[]
 cor=np.zeros_like(cmd)
 for j in range(-N,301):
  jj=max(0,j)
  if j<0:
   req=start+(flat-start)*H((j+N)/N)
  else:
   plane=Q[j]+bias*(1-H(j/60))
   req=(plane+cor)/kh[:,None]-ah
  cmd[active]=req[active]
  ac=(cmd+ground)@D.T
  load=np.maximum(ac,0)*w*(K*r)[:,None]
  us.append(active.copy());commands.append(cmd.copy());loads.append(load@D)
  comp.append(np.maximum(ac,0).max(1));press.append((load/np.maximum(a,1)*1000).max(1))
  obs0=read(loads[-1],lsb).copy();obs0[:,0]+=shift
  trip=(obs0[:,0] >= (.19 if j<=0 else 1.52))|((j>0)&(abs(obs0[:,0]-target[jj,0])>.12))
  acc.append(trip)
  delayed=np.array(acc[-7:])[-1-np.minimum(j+N,d),I]&(d<=j+N)&active
  reason[delayed]='trip';active[delayed]=False
  if j>=0:
   measured=(obs0-plant(plane)@D)
   steps.append((measured@G[j])*g[:,None])
   step=np.array(steps[-7:])[-1-np.minimum(j,d),I]
   step[j<d]=0
   cor-=step/np.maximum(1,np.max(abs(step@D.T),axis=1)/(kh*5))[:,None]
 commands=np.array(commands);loads=np.array(loads)
 E=world(loads[N:]-target[:,None,:]);actual=world(loads)
 A=loads[:,:,0]
 reason[(reason=='go')&np.any(acc,axis=0)]='trip'
 ok=reason=='go' 
 end=np.where(ok,len(A)-1,np.maximum(0,np.sum(us,axis=0)-1))
 cmdstep=np.max(np.abs(np.diff(commands,axis=0)@D.T),axis=(0,2))
 assert abs(loads[0]-obs[I,br]).max()<1e-9
 if record:
  np.savez_compressed(name+'.npz',start_tick=use,commands=commands,load=actual,pressure=np.array(press),target=world(target),alarm_sample=t,stop_tick=br,z=z,vertical=world(np.where(np.arange(len(z))[None,:,None]<=br[:,None,None],obs,0)),vertical_last_tick=br)
 def valid(i,x):return x if ok[i] else ''
 compmax=np.max(comp,axis=0);pressmax=np.max(press,axis=0)
 for i in I:
  q0=base[i]
  rows.append(dict(name=name,index=i,delay=d[i],gain=g[i],K=K[i],ratio=r[i],slope_deg=h[i],bias_um=b[i],lsb_N=lsb,offset_N=shift,status=reason[i],first_tick=np.argmax(obs[i,:,0]>0)if obs[i,:,0].max()>0 else -1,alarm_sample=t[i]if reason[i]!='timeout' else -1,alarm_seen=t[i]+d[i]if reason[i]!='timeout' else -1,brake_tick=br[i],hold_tick=use[i],end_tick=use[i]+end[i],review_tick=valid(i,use[i]+end[i]+d[i]),probe_peak_N=pre[i],probe_step_N=dp[i],probe_end_z_um=z[br[i]],old_init_N=q0['N_init'] if name=='nominal' else '',old_peak_N=q0['N_peak']if name=='nominal' else '',old_end_N=q0['N_end']if name=='nominal' else '',est_K=valid(i,kh[i]),est_slope_deg=valid(i,np.degrees(np.arctan(ah[i,1]/90000))),est_b_um=valid(i,ah[i,0]-ah[i,1]*(C[0]-115)/90),level_peak_N=max(A[:N+1,i]),level_min_N=valid(i,min(A[:N+1,i])),min_N=valid(i,min(A[:,i])),peak_N=max(pre[i],max(A[:,i])),maxstep_N=max(dp[i],max(abs(np.diff(A[:,i])))),post_probe_step_um=cmdstep[i],max_compression_um=compmax[i],peak_kPa=pressmax[i],end_N=valid(i,A[-1,i]),err_N=valid(i,E[-1,i,0]),err_Mx_Nmm=valid(i,E[-1,i,1]),err_My_Nmm=valid(i,E[-1,i,2]),maxerr_N=valid(i,max(abs(E[:,i,0]))),maxerr_Mx_Nmm=valid(i,max(abs(E[:,i,1]))),maxerr_My_Nmm=valid(i,max(abs(E[:,i,2])))))
 for group in np.arange(4):
  sl=rows[-n:][group*81:group*81+81];good=[s for s in sl if s['status']=='go']
  summary=dict(name=name,delay=sl[0]['delay'],gain=sl[0]['gain'],count=len(sl),completed=len(good),**{reason:sum(s['status']==reason for s in sl)for reason in ['estimate','trip','timeout','fast_trip','probe_trip','stroke']})
  for key in 'probe_peak_N level_peak_N peak_N maxstep_N post_probe_step_um peak_kPa max_compression_um'.split():summary[key]=max(s[key] for s in sl)
  for key in 'end_tick review_tick maxerr_N maxerr_Mx_Nmm maxerr_My_Nmm err_N err_Mx_Nmm err_My_Nmm'.split():summary[key]=max((abs(s[key])for s in good),default='')
  summary["min_N"]=min((s["min_N"] for s in good),default="")
  summaries.append(summary)
 print(name,np.unique(reason,return_counts=True),'peak',pre.max(),A.max(),'completed',np.max(abs(E[-1,ok]),axis=0) if ok.any() else None,'time',use.max(),flush=True)
run('nominal',h,b,0,True)
run('fine',h,b,1e-6)
run('coarse',h,b,1e-4)
run('medium',h,b,1e-5)
run('offset',h,b,0,shift=.005)
run('high',h,b+10,0)
run('low',h,b-32,0)
save('cases',rows);save('summary',summaries)
