"""Compact offline checks from stored curves. No MuJoCo or historical package needed."""
import sys,csv,hashlib
import numpy as np
from pathlib import Path
if not __debug__:raise RuntimeError('keep assertions enabled')
out=Path(__file__).resolve().parent
def read(name):
 with (out/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def emit(name,records):
 if '--write' in sys.argv:
  with (out/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
   w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)
 assert read(name)==[{k:str(v) for k,v in r.items()} for r in records]
summary=read('summary')
assert len(summary)==212 and len(read('timing'))==48
base=[r for r in summary if r['dt_us']=='50']
assert len(base)==208
boards='F1 F2 F3 R1 R2 R3'.split()
flags=dict(evidence='PROXY',status='OPEN',valid=0,enable=0)
spans=[];receipt=[];fine=[];groups=[];orders=[]
def first(mask):
 a=np.flatnonzero(mask);return str(a[0]*us) if len(a) else ''
with np.load(out/'traces.npz') as data:
 assert data.files==[r['id'] for r in summary]
 for r in summary:
  key=r['id'];x=data[key];us=int(r['dt_us']);n=len(x)
  assert x.dtype==np.dtype('<f4') and x.shape==(int(r['steps']),18) and np.isfinite(x).all()
  assert hashlib.sha256(x.tobytes()).hexdigest()==r['trace_sha']
  assert all(r[k]==str(v) for k,v in flags.items()) and int(r['last_us'])==(n-1)*us
  for i,b in enumerate(boards):
   loss=r[b+'_loss_us']
   assert np.array_equal(x[:,12+i],np.arange(n)*us<(int(loss) if loss else np.inf))
  force=x[:,0].astype(float)+x[:,2];weight=float(r['weight_N'])
  gap=np.maximum(weight-force,0);pk=x[:,[1,3]].max(1)
  assert abs(gap.sum()*us/1e6-float(r['deficit_Ns']))<1e-5
  assert abs(float(pk.max())-float(r['peak_kPa']))<5e-5
  assert n*us==250000 or float(r['max_dq_rad'])>.1
  assert first(pk>=79)==r['first_79_us']
  assert first(force==0)==r['first_zero_us'] and first((x[:,4]>0)&(x[:,5]>0))==r['first_clear_us']
  assert first(x[:,6]>=10)==r['first_drop10_us']
  for cond,mask in [('zero_N',force==0),('both_clear',(x[:,4]>0)&(x[:,5]>0)),('overpressure',pk>=79)]:
   for a,z in np.flatnonzero(np.diff(np.r_[False,mask,False])).reshape(-1,2):
    spans.append(dict(id=key,condition=cond,begin_us=a*us,end_exclusive_us=z*us,duration_us=(z-a)*us,at_end=int(z==n),**flags))
  if us==5:
   coarse=next(a for a in base if a['id']==key+'0')
   fine.append(dict(id=key,peak5_kPa=r['peak_kPa'],peak50_kPa=coarse['peak_kPa'],first79_5_us=r['first_79_us'],first79_50_us=coarse['first_79_us'],difference_kPa=abs(float(coarse['peak_kPa'])-float(r['peak_kPa'])),**flags))
  receipt.append(dict(exchange='Integration13',id=key,stop_us=r['stop_us'],dt_us=us,full_sha=r['full_sha'],run_id='',engine_sha='',observed_sha='',reference='',first_diff_us='',channel='',reason='',support_witness='',**flags))
def result(rows,id):
 worst=max(rows,key=lambda r:float(r['peak_kPa']));earliest=min([int(r['first_dq01_us']) for r in rows if r['first_dq01_us']] or [''])
 return dict(group=id,n=len(rows),ge79=sum(bool(r['first_79_us']) for r in rows),half=sum(bool(r['first_half_us']) for r in rows),zero=sum(bool(r['first_zero_us']) for r in rows),clear=sum(bool(r['first_clear_us']) for r in rows),drop10=sum(bool(r['first_drop10_us']) for r in rows),dq01=sum(bool(r['first_dq01_us']) for r in rows),earliest_dq_us=earliest,peak_kPa=worst['peak_kPa'],peak_id=worst['id'],deficit_50ms_max_Ns=max(float(r['deficit_50ms_Ns']) for r in rows),**flags)
for mode in dict.fromkeys(r['mode'] for r in base):
 group=[r for r in base if r['mode']==mode];assert len(group)==8
 groups.append(result(group,mode))
for case in dict.fromkeys(r['case'] for r in base):
 group=[r for r in base if r['case']==case and r['mode'].endswith('_2000') and r['mode'][:3]!='all'];assert len(group)==6
 low=min(group,key=lambda r:float(r['peak_kPa']));high=max(group,key=lambda r:float(r['peak_kPa']))
 orders.append(dict(case=case,spacing_us=2000,peak_min=low['peak_kPa'],min_mode=low['mode'],peak_max=high['peak_kPa'],max_mode=high['mode'],span_kPa=float(high['peak_kPa'])-float(low['peak_kPa']),**flags))
emit('cases',groups);emit('orders',orders);emit('intervals',spans);emit('refine',fine);emit('receipt',receipt)
print('checked',len(summary),sum(int(r['steps']) for r in summary),len(groups),len(spans),len(fine))
if (out/'hips5.csv').exists():
 extra=[]
 with np.load(out/'hips5.npz') as hips:
  for r in read('hips5'):
   k=r['id'];x=hips[k]
   assert hashlib.sha256(x.tobytes()).hexdigest()==r['trace_sha']
   assert x.shape==(int(r['steps']),18) and np.all(x[:,12:]==[0,0,0,1,0,1])
   assert abs(float(x[:,[1,3]].max())-float(r['peak_kPa']))<5e-5
   coarse=next(a for a in base if a['id']==k+'0')
   extra.append(dict(id=k,peak5_kPa=r['peak_kPa'],peak50_kPa=coarse['peak_kPa'],first79_5_us=r['first_79_us'],first79_50_us=coarse['first_79_us'],difference_kPa=abs(float(coarse['peak_kPa'])-float(r['peak_kPa'])),**flags))
 assert len(extra)==4
 emit('hips_compare',extra)
 print('extra',len(extra))
