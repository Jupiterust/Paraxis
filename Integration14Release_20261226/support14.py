"""I14. Offline reaction study. Vertical unilateral restraints + output-side catch proxies."""
from kernel14 import b,k,np,mj,root,old
from pathlib import Path
import sys,csv,math,hashlib,json
from functools import lru_cache
b.restore=lru_cache(None)(b.restore)
points=np.array([[-80.,23.5,0],[40.,-66.5,0],[40.,113.5,0]])*.001
names='LM1 LM2 LM3 LM4 LN1 LN2 RM1 RM2 RM3 RM4 RN1 RN2'.split()
cols='time_us L_N L_kPa R_N R_kPa drop_mm max_dq_rad speed_rad_s roll_deg pitch_deg vx_m_s vy_m_s vz_m_s closure_mm'.split()
cols+= [p+'_'+j for p in ['A','B','C'] for j in 'travel_mm speed_m_s N'.split()] + ['limb_Nm','limb_absorb_W','power_W','force_deficit_N','left_gap_mm','right_gap_mm','com_z_mm','com_vz_m_s']+['q_'+n for n in names]+['catch_'+n for n in names]+['v_'+n for n in names]
schedule={'zero':np.zeros(12),'seq':np.arange(12)*500.,'rev':np.arange(11,-1,-1)*500.,'hips':np.array([0]*4+[4000]*2+[0]*4+[2000]*2),'LN2':np.array([5500]*5+[0]+[5500]*6)}
def simulate(case,tag='nom',policy='seq',dt_us=50,ms=200,free_mm=1.,rate=25.,damping=300.,dead=-1,limb='none',lag_us=2000,slack_deg=0,cap_N=1e6,fade_us=0,delay_us=0):
 m,z,ix=b.restore(case);assert [m.actuator(i).name for i in range(12)]==names
 d=mj.MjData(m);dt=m.opt.timestep=dt_us*1e-6;mj.mj_setState(m,d,z['state'],k.spec)
 assert np.array_equal(z['state'],k.state(m,d)) and m.body(1).name=='g0'
 assert np.array_equal(m.jnt_dofadr[m.actuator_trnid[:12,0]],z['iv'])
 J=np.empty((6,m.nv));flat=np.zeros(720);hist=z['b'].copy()
 v=z['iv'];q=z['iq'];q0=d.qpos[q].copy();z0=d.qpos[2];tau=d.ctrl[:12].copy()
 assert not d.ctrl[12:].any()and not d.xfrc_applied.any()and not m.dof_damping[v].any()
 loss=schedule[policy];n=ms*1000//dt_us;t=(np.arange(n)*dt_us)[:,None]
 cmd=(t<loss)*tau if not fade_us else np.minimum(1,np.maximum(0,1-(t-loss)/fade_us))*tau
 start=loss+fade_us+lag_us
 use=np.array([int(limb=='all' or limb=='hip8' and j not in [4,5,10,11] or limb=='lh4'and j<4 or limb=='noRN'and j<10 or limb.startswith('except')and names[j]!=limb[6:]or limb=='left'and j<6 or limb=='ankle'and j in [4,5,10,11]or limb=='R2'and j in [8,9]or limb=='six'and j in [0,1,2,3,4,5])for j in range(12)],bool)
 K=np.array([20000.]*6+[800.]*6);C=np.array([50.]*6+[40.]*6);limit=np.array([17.]*6+[4.,4.,2.5,2.5,4.,4.])
 lam=np.ones(3)
 if dead>=0:lam[dead]=0.
 ref=q0.copy();engaged=np.zeros(12,dtype=bool);x=np.empty((n,len(cols)))
 ck,skew,ct,shape,terrain,edge=map(float,[z[j] for j in ('ck','skew','ct','shape','terrain','edge')])
 mg=float(b.seeds[case]['weight_N'])
 for i,r in enumerate(x):
  now=i*dt_us;mj.mj_step1(m,d);assert d.ncon==0;d.qfrc_applied[:]=0
  if i==0:
   initial=d.xmat[1].reshape(3,3).copy();off=points@initial;com0=d.subtree_com[1].copy()
   stat=np.linalg.solve(np.c_[np.ones(3),points[:,:2]].T,mg*np.r_[1.,(com0-d.xpos[1])[:2]])
  r[0]=now
  for h,body in enumerate(z['foot']):
   mj.mj_jacBody(m,d,J[:3],J[3:],body);tw=J@d.qvel;pos=d.xpos[body];A=d.xmat[body]
   G=k.field(z['P'][h],pos,A,int(shape),terrain,edge) if h else flat
   w,gap,_,pk,*_=k.gridstep(z['P'][h],pos,A,tw,z['ka'][h],z['area'][h],hist[h],dt,ck+skew*(2*h-1),ct,.55,0,G)
   d.qfrc_applied[:]+=J.T@w;r[1+2*h:3+2*h]=w[2],pk;r[27+h]=gap*1000
  mj.mj_jacBody(m,d,J[:3],J[3:],1)
  T=d.xmat[1].reshape(3,3);rel=T@initial.T;arms=off@T.T
  jac=J[2]+arms[:,1:2]*J[3]-arms[:,:1]*J[4]
  travel=(z0-d.qpos[2]-arms[:,2])*1000-free_mm;speed=-jac@d.qvel
  force=np.maximum(0,np.minimum(cap_N,rate*travel+damping*speed))*(travel>0)*lam*(now>=delay_us)
  d.qfrc_applied[:]+=force@jac
  dq=d.qpos[q]-q0;vel=d.qvel[v];br=np.zeros(12)
  if limb!='none':
   new=(now>=start)&use&~engaged;ref[new]=d.qpos[q][new];engaged|=new
   dev=d.qpos[q]-ref;play=abs(dev)-slack_deg*np.pi/360
   br=-np.sign(dev)*np.minimum(limit,np.maximum(0,K*play+C*np.sign(dev)*vel))*engaged*(play>0)
   d.qfrc_applied[v]+=br
  d.ctrl[:12]=cmd[i]
  mj.mj_subtreeVel(m,d)
  r[5:14]=1000*(z0-d.qpos[2]),abs(dq).max(),abs(vel).max(),math.degrees(math.atan2(rel[2,1],rel[2,2])),math.degrees(math.asin(-rel[2,0])),*d.qvel[:3],abs(d.efc_pos[:42]).max()*1e3
  r[14:23:3]=travel;r[15:23:3]=speed;r[16:23:3]=force
  r[23:27]=abs(br).max(),-br@vel,force@speed,mg-r[1]-r[3]-force.sum()
  r[29:31]=(com0[2]-d.subtree_com[1,2])*1000,d.subtree_linvel[1,2]
  r[31:43]=dq;r[43:55]=br;r[55:67]=vel
  mj.mj_step2(m,d)
  if r[6]>.1 or r[5]>=50:
   x=x[:i+1];break
 assert np.isfinite(x).all() and not sum(d.warning.number)
 f=x[:,16:23:3];total=f.sum(1)
 def first(y):
  a=np.flatnonzero(y);return int(x[a[0],0])if len(a)else ''
 p=x[:,[2,4]].max(1);drop=x[:,5];deg=x[:,6]
 window=x[-max(1,20000//dt_us):]
 momentum=np.cumsum(x[:-1,26])*dt+mg/9.81*(x[1:,30]-x[0,30])
 rec=dict(id=case+'_'+tag+'_'+str(dt_us),case=case,tag=tag,policy=policy,dt_us=dt_us,horizon_ms=ms,free_mm=free_mm,k_N_mm=rate,d_Ns_m=damping,dead=dead,limb=limb,lag_us=lag_us,slack_deg=slack_deg,cap_N=cap_N,fade_us=fade_us,delay_us=delay_us,steps=len(x),weight_N=mg,A0_N=stat[0],B0_N=stat[1],C0_N=stat[2],first_N_us=first(total>1),first_half_us=first(total>=mg/2),peak_N=total.max(),peak_one_N=f.max(),peak_A_N=f[:,0].max(),peak_B_N=f[:,1].max(),peak_C_N=f[:,2].max(),peak_kPa=p.max(),first79_us=first(p>=79),first10_us=first(drop>=10),first01_us=first(deg>.1),first05_us=first(deg>=.05),drop_mm=drop.max(),stroke_mm=max(0,x[:,14:23:3][:,lam>0].max()),max_rad=deg.max(),max_axis=names[abs(x[:,31:43]).max(0).argmax()],tilt_deg=np.linalg.norm(x[:,8:10],axis=1).max(),energy_in_J=(f*x[:,15:23:3]).clip(min=0).sum()*dt,energy_out_J=(-(f*x[:,15:23:3])).clip(min=0).sum()*dt,impulse_Ns=total.sum()*dt,limb_peak_Nm=x[:,23].max(),limb_absorb_J=x[:,24].clip(min=0).sum()*dt,com_error_Ns=abs(momentum).max(),end_vz20_m_s=abs(window[:,12]).max(),end_speed20_rad_s=window[:,7].max(),end_N=total[-1],first_zero_us=first((x[:,1]+x[:,3])==0),max_closure_mm=x[:,13].max(),status='PROXY',valid=0,enable=0)
 rec['screen']=int(len(x)==n and p.max()<79 and drop.max()<10 and deg.max()<.05)
 rec['sha256']=hashlib.sha256(x.astype('<f4').tobytes()).hexdigest()
 return rec,x.astype('<f4')
if __name__=='__main__':
 for v in [dict(tag='none',rate=0,damping=0,policy='zero'),{},dict(limb='all'),dict(limb='left',slack_deg=.02)]:
  r,x=simulate('R_deep',**v)
  print([r[n] for n in 'tag steps first_N_us peak_N peak_one_N peak_kPa drop_mm max_rad max_axis com_error_Ns screen'.split()])

