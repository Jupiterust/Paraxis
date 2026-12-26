"""Standard library joins and independent release checks."""
from pathlib import Path as P
import os,sys,csv,json,hashlib,collections,math,io
if not __debug__:raise RuntimeError('need assertions')
root=P(__file__).resolve().parent
def tab(n):
 with (root/(n+'.csv')).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def js(n):return json.loads((root/(n+'.json')).read_bytes())
def h(b):return hashlib.sha256(b).hexdigest()
def checkrecords(arr):
 prev='0'*64
 for i,item in enumerate(arr):
  copy=dict(item);digest=copy.pop('sha')
  assert copy['prev']==prev and copy['no']==i
  assert not copy['valid'] and not copy['enable'] and copy['hw_net_torque_Nm'] is None
  prev=h(json.dumps(copy,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
  assert digest==prev
 assert len(arr)==js('receipt')['count'] and prev==js('receipt')['last_sha']
def when(local,offset,u):
 assert all(math.isfinite(t)for t in (local,offset,u)) and u>=0
 return local+offset-u,local+offset+u
def order(a,b):return 'before'if a[1]<b[0]else 'after'if a[0]>b[1]else 'unknown'
def audit():
 for n,hx in js('contract')['evidence'].items():assert h((root/n).read_bytes())==hx,n
 assert js('contract')['img_sha256'] in (root/'arm.log').read_text()
 s=tab('summary');a=tab('axes15');e=tab('electric/return');u=tab('wave14');m=tab('motion/results')
 assert len(s)==14 and len(a)==24 and len(e)==122 and len(u)==244 and len(m)==15
 assert len(tab('mj_return'))==9 and all(d['receipt']=='OPEN'for d in tab('mj_return'))
 assert sum(int(d['ticks'])for d in s)==105822 and sum(int(d['confirmed'])for d in s)==105818
 assert sum(d['mode'] in ('4','5')and d['ticks']==d['confirmed']for d in s)==4
 assert len(tab('observer'))==908 and len(tab('queue_faults'))==154 and js('queue')['physical_verified']==0
 assert sum(d['status']=='OPEN'for d in tab('validation'))==18
 x=[json.loads(l)for l in (root/'faults.jsonl').read_text().splitlines()]
 checkrecords(x)
 assert len(x)==75 and sum(d['kind']=='FIRST_UNSENT'for d in x)==8
 for d in s:
  events=[i for i in x if i['case']==d['case']]
  assert len(events)==int(d['records']) and events[-1]['mode']==int(d['mode']) and events[-1]['history']==int(d['history'])
  assert all(l['seq']<r['seq']and l['history']&r['history']==l['history']for l,r in zip(events,events[1:]))
 assert sum(d['same_tick_error']=='1'for d in tab('sync'))==4
 assert sum(i['physics']not in ['window_only','powered_window']for i in m)==11
 assert sum(int(i['steps'])for i in m)==174655
 assert sum(int(i['strict'])for i in tab('update_m/observed'))==25
 assert sum(int(i['partial'])for i in tab('record_windows'))==6
 assert sum(i['early_covers_last']=='0'for i in tab('terminal_windows'))==2
 assert order(when(20,-4,3),when(19,0,1))=='unknown'
 assert order(when(20,-4,1),when(19,0,1))=='before'
 assert order(when(20,1,1),when(19,0,1))=='unknown'
 for d in e:
  assert d['status']=='OPEN'and not d['run_id']
  for key in 'AB':
   axis=d['physical_'+key]
   assert len([r for r in a if r['axis']==axis and r['board']==d['board'] and r['physical']==key])==2
   assert len([r for r in u if r['axis']==axis and r['board']==d['board']and r['test_id']==d['test_id']and r['physical']==key])==1
 for n in ('axes15','joint_stream','joint_return','wave14','observer','validation','sync','summary','windows','record_windows','terminal_windows','queue_faults','motion/results','electric/return','boundary'):
  assert all(x['valid']==x['enable']=='0'for x in tab(n)),n
 print('A1 PASS | 75 events linked / 244 physical keys / 18 OPEN')
if __name__=='__main__':audit()

