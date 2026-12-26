"""Offline evidence join and consistency checks. Never grants permission."""
from pathlib import Path as P
import io,csv,sys,math,itertools,collections
if not __debug__:raise RuntimeError()
def rd(n):
 with P(n+'.csv').open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def emit(n,rows):
 buf=io.StringIO();w=csv.DictWriter(buf,rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 p=P(n+'.csv')
 if '--write'in sys.argv:p.write_bytes(buf.getvalue().encode('utf8'))
 else:assert buf.getvalue()==p.read_text(encoding='utf8'),n
def key(r):return r['test_id'],r.get('board',r.get('branch'))
def indexed(n,k):
 t=rd(n);out={key(r):r for r in t}
 assert len(t)==len(out)==k and all(r['status']=='OPEN'and r['valid']==r['enable']=='0'for r in t)
 return out
matrix=indexed('supply/acceptance',122);pend=indexed('supply/pending',122)
assert matrix.keys()==pend.keys()
m={}
for r in rd('axes/tau0'):
 assert m.setdefault((r['board'],r['physical']),r['axis'])==r['axis']
assert len(m)==len(set(m.values()))==12
for role in ['Drive','Motion','Supply']:
 t=indexed('drive/'+role+'_return',78)
 assert t.keys()<=matrix.keys()
 for k,r in t.items():
  assert r['case']==matrix[k]['case']and r['verdict']=='MISSING'
  for j in 'AB':assert r['axis_'+j]in ('',m[k[1],j])
 if role=='Drive':template=t
 else:assert t.keys()==template.keys()
wave=[]
for k,a in matrix.items():
 b=k[1];p=pend[k]
 assert p['verdict']=='MISSING'
 for j in 'AB':
  assert m[b,j]==a['physical_'+j]==p['physical_'+j]
  wave.append(dict(test_id=k[0],board=b,physical=j,axis=m[b,j],case=a['case'],has_78_subset=int(k in template),**dict.fromkeys('run_id event_id source_sha256 serial common_zero_us clock_id offset_us uncertainty_us local_us polarity ef_V v5_V witness gate_active phase_U_A phase_V_A phase_W_A source_A core_A core_V net_Nm catch_Nm support_A_N support_B_N support_C_N left_N right_N calibration_ref trace_sha256'.split(),''),valid=0,enable=0,status='OPEN'))
emit('wave14',wave)
def order(x,y):
 # input tuple local timestamp, offset from local to shared, uncertainty
 if not x or not y:return 'UNKNOWN'
 for r in (x,y):
  if len(r)!=3 or not all(type(v) in (int,float) and math.isfinite(v)for v in r)or r[2]<0:return 'UNKNOWN'
 g=y[0]+y[1]-x[0]-x[1]
 if abs(g)<=x[2]+y[2]:return 'OVERLAP'
 return 'BEFORE'if g>0 else 'AFTER'
assert [order((10,-5,2),r)for r in [None,(1,0,-1),(float('nan'),0,0),(2,0,1),(1,0,1),(9,0,1)]]==['UNKNOWN']*3+['OVERLAP','AFTER','BEFORE']
for board in ('R1','R3'):
 t=[r for r in rd('supply/permit_logic')if r['board']==board]
 assert len(t)==128 and len({tuple(list(r.values())[1:8])for r in t})==128
 for r in t:
  go=all(r[j]=='1'for j in 'LAT FP FR HW_OK BR_ON'.split())
  assert go==bool(int(r['GO']))and (go and '0'in (r['A_PERM'],r['B_PERM']))==bool(int(r['GO_while_permit_missing']))
 assert sum(int(r['GO_while_permit_missing']) for r in t)==3
 C=sum(float(r['nominal_uF'])for r in rd('supply/caps')if r['board']==board and r['population']=='FIT')*1e-6
 assert math.isclose(C,.0030154)
 for r in rd('supply/energy'):
  if r['board']==board:
   e=5e-7*float(r['C_uF'])*(float(r['screen_V'])**2-float(r['start_V'])**2)
   assert math.isclose(e/float(r['constant_W']),float(r['ideal_cross_us'])*1.e-6)
t=rd('supply/part_delta');assert len(t)==16 and len(set(r['C19_ref']for r in t))==8
assert all(r['population']=='DNP'and r['N_MPN']=='WSLP2512R0100FEA' and r['C19_MPN']=='CU49-150M-19'for r in t)
e=rd('drive/ef_corners')
t={j:[float(r['ratio']) for r in e if r['case']==j]for j in {r['case']for r in e}}
assert t['healthy']==t['FLT_die_open']and max(t['healthy'])<.90<min(t['signal_open'])
assert sum(int(r['veto'])==0 and r['case']!='healthy' for r in e)==6*128
assert [r['mask']for r in rd('drive/veto_rows')if r['version']=='19'and r['EF_no_fault']=='0']==['767','2815']
assert sum(int(r['veto_A'])for r in rd('drive/ankle_truth'))==13120
assert sum(int(r['logical_survivors'])for r in rd('drive/hip_guard'))==4
print('122 board tests,',len(wave),'wave headers; 78 common challenges; no permission issued')
