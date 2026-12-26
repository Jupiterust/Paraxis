"""Offline review of one six-board BLACKOUT capture. Never authorizes operation."""
from pathlib import Path as P
import sys,csv,hashlib,math,re
base=P(__file__).resolve().parent
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:
  t=csv.DictReader(f);require(len(t.fieldnames)==len(set(t.fieldnames)),'header')
  a=list(t);require(all(None not in x and None not in x.values() for x in a),'shape');return a
def require(val,key):
 if not val:raise ValueError(key)
def num(x):
 v=float(x);require(math.isfinite(v),'bad time');return v
def template(case):
 rows=[r for r in read(base/'physics/timing.csv')if r['case']==case]
 require(len(rows)==6,'case')
 blank='run_id event_id alignment_ref stop_common_us stop_uncertainty_us'
 for k in 'ds':
  blank+=' '+' '.join(k+'_'+v for v in 'serial version_sha256 calibration_ref clock_id offset_us uncertainty_us trigger_us trace_sha256 long_trace_sha256'.split())
 blank+=' supply_command_us forward_last_us reverse_last_us gate_off_us phase_A_last_us phase_B_last_us torque_A_lost_us torque_B_lost_us threshold_ref torque_trace_sha256 no_reclose_witness'
 return [dict(**{k:r[k]for k in 'case board axis_A axis_B stop_us seed_sha status valid enable'.split()},test_id='SYSTEM-BLACKOUT',**dict.fromkeys(blank.split(),''))for r in rows]
def check(rows,root):
 require(len(rows)==6,'size')
 expected={r['board']:r for r in template(rows[0]['case'])}
 require({r['board']for r in rows}==set(expected),'board')
 for k in 'run_id event_id alignment_ref stop_common_us stop_uncertainty_us'.split():require(len({r[k]for r in rows})==1,k)
 result={};cache=set();timings=[]
 for r in rows:
  exp=expected[r['board']]
  require(set(r)==set(exp)and all((r[k]==v if v else r[k].strip()not in ('','TBD','OPEN','UNKNOWN')) for k,v in exp.items()),'incomplete or wrong identity')
  for k,v in r.items():
   if k.endswith('_sha256'):
    require(re.fullmatch('[0-9a-f]{64}',v),'sha256')
    if v not in cache:
     f=root/v;require(f.resolve().parent==root.resolve() and f.stat().st_size>0,'missing capture')
     with f.open('rb')as t:require(hashlib.file_digest(t,'sha256').hexdigest()==v,'evidence mismatch')
     cache.add(v)
  stop=num(r['stop_common_us']);du=num(r['d_uncertainty_us']);su=num(r['s_uncertainty_us']);u=num(r['stop_uncertainty_us'])
  require(min(du,su,u)>=0,'uncertainty')
  def relative(k,prefix='d'):return num(r[k])+num(r[prefix+'_offset_us'])-stop
  require(abs(relative('d_trigger_us')-relative('s_trigger_us','s'))<=du+su,'clock')
  supply=[relative(k,'s')for k in ['supply_command_us','forward_last_us','reverse_last_us']]
  gate=relative('gate_off_us')
  for side in 'AB':
   axis=r['axis_'+side];t=relative('torque_'+side+'_lost_us');e=du+u
   require(t>=e and math.isfinite(t+e) and t+e<=250000,'entry or horizon')
   result[axis]=[t-e,t,t+e]
   values=[*supply,su+u,gate,relative('phase_'+side+'_last_us'),*result[axis]]
   require(all(map(math.isfinite,values)),'nonfinite')
   timings.append([r['board'],axis,*values,'OBSERVED_UNVERIFIED',0,0])
 require(len(result)==12,'axes')
 return result,timings
def save(path,rows):
 with path.open('x',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def test():
 import tempfile
 t=template('R_miss')
 with tempfile.TemporaryDirectory()as d:
  raw=P(d);h=hashlib.sha256(b'dummy').hexdigest();(raw/h).write_bytes(b'dummy')
  for r in t:
   for k,v in r.items():
    if not v:r[k]=h if k.endswith('_sha256') else ('0'if k.endswith('_us')else 'test')
   r.update(torque_A_lost_us='20',torque_B_lost_us='40',d_offset_us='3',s_offset_us='3',d_uncertainty_us='1')
  m,a=check(t,raw);require(m['LN1']==[42,43,44] and m['LN2']==[22,23,24],'swapped')
  for k,v in [('board','R1'),('run_id','other'),('event_id',''),('stop_common_us','19'),('d_offset_us','9'),('s_uncertainty_us','-1'),('enable','1'),('axis_A','bad'),('torque_trace_sha256','0'*64),('torque_B_lost_us','nan'),('torque_A_lost_us','-5'),('reverse_last_us',''),('test_id','')]:
   z=[x.copy()for x in t];z[0][k]=v
   try:check(z,raw)
   except (ValueError,FileNotFoundError):continue
   raise RuntimeError(k)
 print('bridge synthetic alignment 1/1, reject 13/13')
if __name__=='__main__':
 if len(sys.argv)==1:test()
 elif sys.argv[1]=='--template':save(P(sys.argv[3]),template(sys.argv[2]))
 else:
  src=P(sys.argv[1]).resolve();rows=read(src);m,a=check(rows,src.parent/'raw')
  with src.with_suffix('.aligned.csv').open('x',encoding='utf-8-sig',newline='')as f:
   w=csv.writer(f);w.writerow('board axis source_cmd_us fwd_last_us rev_last_us supply_unc_us gate_off_us phase_last_us loss_min_us loss_us loss_max_us status valid enable'.split());w.writerows(a)
  if '--replay'in sys.argv:
   sys.path.insert(0,str(base/'physics'));import split13
   for i in range(3):
    r,x=split13.replay(rows[0]['case'],{k:v[i]for k,v in m.items()},5)
    print('PROXY ONLY',i,r['peak_kPa'],r['first_drop10_us'],r['full_sha'])
