"""Independent reduction of every float32 witness, without simulation/GPIO."""
import sys,math,hashlib,json,collections
from coord14 import P,rd,emit
import numpy as np
def match(x,y,tol=2e-5):assert math.isclose(x,float(y),abs_tol=tol,rel_tol=2e-6),(x,y)
def sha(x):return hashlib.sha256(x.tobytes()).hexdigest()
refs={};aN=asteps=0
for tab,arr in [('summary','traces'),('ln2','ln2')]:
 with np.load('axes/'+arr+'.npz',allow_pickle=False)as zz:
  t=rd('axes/'+tab)
  assert len(t)==len(set(zz.files))==len(zz.files)
  for r in t:
   i=r['id'];x=zz[i];aN+=1;asteps+=len(x)
   assert sha(x)==r['trace_sha']and x.shape==(int(r['steps']),12)and np.isfinite(x).all()
   p=x[:,[1,3]].max(1);match(p.max(),r['peak_kPa']);match(x[:,6].max(),r['max_drop_mm']);match(x[:,8].max(),r['max_dq_rad'])
   match(np.maximum(0,float(r['weight_N'])-x[:,0].astype(float)-x[:,2]).sum()*int(r['dt_us'])*1.e-6,r['deficit_Ns'])
   if tab=='summary'and int(r['dt_us'])==50 and r['mode']==('lateLN2'if r['case']=='R_miss'else 'rot02'):refs[r['case']]=x
cases=[];rows=[];seen=set()
sets=['support','extra','hold']+([]if '--partial'in sys.argv else ['margin','timing'])
for src in sets:
 with np.load(src+'.npz',allow_pickle=False)as zz:
  ts=rd(src);assert len(ts)==len(zz.files)==len(set(zz.files))
  for r in ts:
   i=r['id'];assert i not in seen;seen.add(i)
   x=zz[i];assert sha(x)==r['sha256']and x.shape==(int(r['steps']),67)and x.dtype=='<f4' and np.isfinite(x).all()
   if r['tag']=='none':
    y=refs[r['case']];assert np.array_equal(y[:,[0,1,2,3,4,5,6,7,8,9,11]],x[:,[1,2,3,4,27,28,5,12,6,7,13]]),i
   x=x.astype(float);h=int(r['dt_us']);dt=h*1e-6;n=len(x);mg=float(r['weight_N'])
   assert np.array_equal(x[:,0],np.arange(n)*h)
   p=x[:,[2,4]].max(1);speed=x[:,15:23:3];travel=x[:,14:23:3];f=x[:,16:23:3]
   f1=np.clip(float(r['k_N_mm'])*travel+float(r['d_Ns_m'])*speed,0,float(r['cap_N']))*(travel>0)
   f1[x[:,0]<float(r['delay_us'])]=0
   if int(r['dead'])!=-1:f1[:,int(r['dead'])]=0
   assert abs(f-f1).max()<.0001,(i,abs(f-f1).max())
   wb=-(x[:,43:55]*x[:,55:67]).sum(1);ws=f*speed
   assert abs(x[:,24]-wb).max()<1.e-4 and abs(x[:,25]-ws.sum(1)).max()<1.e-4
   assert np.allclose(abs(x[:,31:43]).max(1),x[:,6])
   tot=f.sum(1);deficit=mg-tot-x[:,1]-x[:,3]
   err=abs(np.cumsum(deficit[:-1])*dt+mg/9.81*(x[1:,30]-x[0,30])).max()
   for v,j in [(err,'com_error_Ns'),(tot.max(),'peak_N'),(f.max(),'peak_one_N'),(p.max(),'peak_kPa'),(x[:,5].max(),'drop_mm'),(x[:,6].max(),'max_rad'),(ws.clip(min=0).sum()*dt,'energy_in_J'),((-ws).clip(min=0).sum()*dt,'energy_out_J'),(tot.sum()*dt,'impulse_Ns'),(wb.clip(min=0).sum()*dt,'limb_absorb_J')]:match(v,r[j])
   def first(b):return int(x[b,0][0])if b.any()else ''
   for v,j in [(tot>1,'first_N_us'),(tot>=mg/2,'first_half_us'),(p>=79,'first79_us'),(x[:,1]+x[:,3]==0,'first_zero_us')]:
    assert str(first(v))==r[j],(i,j,first(v),r[j])
   assert int(r['screen'])==int(n*h==int(r['horizon_ms'])*1000 and p.max()<79 and x[:,5].max()<10 and x[:,6].max()<.05)
   br=abs(x[:,43:55]);on=br>.01;lim=np.array([17]*6+[4,4,2.5,2.5,4,4])
   assert np.all(br<=lim+1.e-5)
   rows.append(dict(id=i,first_catch_gt_0p01Nm_us=first(on.any(1)),first_limit_us=first((br==lim).any(1)),limit_axis_count=int((br==lim).any(0).sum()),first_threepoint_gt1N_us=first(tot>1),time_peak_kPa_us=int(x[p.argmax(),0]),peak_total_N=tot.max(),peak_one_N=f.max(),peak_N_at_us=int(x[tot.argmax(),0])if tot.max()else '',peak_foot_plus_support_N=(mg-deficit).max(),catch_positive_work_J=(-x[:,43:55]*x[:,55:67]).clip(min=0).sum()*dt,catch_return_J=(x[:,43:55]*x[:,55:67]).clip(min=0).sum()*dt,contact_return_J=(-ws).clip(min=0).sum()*dt,com_residual_Ns=err,both_foot_zero_us=h*int(np.sum((x[:,1]+x[:,3])==0)),both_gaps_positive_us=h*int(np.sum((x[:,27:29]>0).all(1))),left_zero_us=h*int(np.sum(x[:,1]==0)),right_zero_us=h*int(np.sum(x[:,3]==0)),status='OPEN',valid=0,enable=0))
   cases.append(r)
 print(src,len(ts),flush=True)
assert len([r for r in cases if r['tag']=='none'])==6
out=[]
for tag in dict.fromkeys(r['tag']for r in cases):
 rs=[r for r in cases if r['tag']==tag]
 def mx(j):return max(float(r[j])for r in rs)
 out.append(dict(tag=tag,n=len(rs),screen=sum(int(r['screen'])for r in rs),over79=sum(bool(r['first79_us'])for r in rs),foot_zero=sum(bool(r['first_zero_us'])for r in rs),max_kPa=mx('peak_kPa'),max_drop_mm=mx('drop_mm'),max_rad=mx('max_rad'),max_total_N=mx('peak_N'),max_one_N=mx('peak_one_N'),max_end_speed=mx('end_speed20_rad_s'),valid=0,enable=0))
sn={(r['case'],r['tag']):r for r in cases}
conv=[]
for case,j in sn:
 if j not in ['mid','fine','longFine']:continue
 b=sn[case,'long'if j=='longFine'else 'nom'];r=sn[case,j]
 conv.append(dict(id=r['id'],ref=b['id'],**{'diff_'+k:float(r[k])-float(b[k])for k in 'peak_kPa peak_N drop_mm max_rad screen'.split()}))
assert len(conv)==18
print('max momentum error',max(r['com_residual_Ns']for r in rows),'Ns',len(cases))
if '--partial'in sys.argv:sys.exit()
emit('independent',rows);emit('comparison',out);emit('refinement',conv)
meter=dict(axis_sims=aN,axis_steps=asteps,mechanical_sims=len(cases),mechanical_steps=sum(int(r['steps'])for r in cases),debug_sanity_separate=4,debug_steps=14416,health_vectors=544563,quiet_vectors=4096,mock_timeline_steps=9,hardware_tests=0,measured_waveforms=0,historical_math_added=0,release=0)
print(meter)
p=P('meter.json')
if '--write'in sys.argv:p.write_text(json.dumps(meter,indent=2))
else:assert json.loads(p.read_text())==meter


