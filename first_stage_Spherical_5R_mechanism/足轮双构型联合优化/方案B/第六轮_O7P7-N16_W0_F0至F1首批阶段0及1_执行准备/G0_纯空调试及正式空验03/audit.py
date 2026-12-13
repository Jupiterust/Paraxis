"""Read-only. python -I -B audit.py package.zip. No study or supervisor imports."""
import hashlib,json,sys,zipfile
from pathlib import Path
def h(b):return hashlib.sha256(b).hexdigest()
def req(b):
 if not b:raise ValueError('audit condition failed')
def chain(read,prefix):
 head='0'*64;events=[]
 for i,b in enumerate(read(prefix+'journal.jsonl').splitlines(True),1):
  a=json.loads(b)
  req(a['seq']==i and a['previous']==head)
  if events:req(a['ns']>=events[-1]['ns'])
  events.append(a);head=h(b)
 return events,head
def inspect(read,ver,rid):
 vr=ver+'/';pr=(vr if rid!='formal' else '')+rid+'/'
 cfg=json.loads(read(vr+'freeze.json'))
 for n,v in cfg['files'].items():req(h(read(vr+n))==v)
 events,head=chain(read,pr)
 begin=events[0];cases=begin['planned']
 req(h(read(vr+'freeze.json'))==begin['freeze_sha'])
 req(begin['authorization']==cfg['JP'] and cfg['dry_only'])
 req(begin['clock_start']==json.loads(read('clock.json'))['start'])
 req(begin['stage_limit']==begin['clock_start']+810_000_000_000 and begin['total_limit']==begin['clock_start']+2610_000_000_000)
 summary=json.loads(read(pr+'empty_result.json'))
 close=json.loads(read(pr+'close.json'))
 req(close['final_hash']==head and close['after_flush_ns']<begin['stage_limit'])
 req(h(read(pr+'empty_result.json'))==events[-1]['output_sha'])
 req(summary['previous']==events[-1]['previous'] and not summary['G0_release'])
 req(not summary['real_slots'] and not summary['real_primitives'] and summary['LP']==summary['roots']==summary['CAD']==0)
 req(events[-1]['passed_empty'] and cases==summary['passed'] and not summary['stop'])
 req(cases==['nul_denied','first_query','both_queries','abort_tree','test']+['fault_'+stage+'_'+kind for stage in ('reserve','return') for kind in ('write','truncated','readback','collision','lost')]+['normal_tree','short','tree'])
 req(all(x['run']==rid and x['scope'].startswith('EMPTY/') and x['program']==cfg['files']['supervisor.py'] for x in events))
 req([r['unit'] for r in events if r['event']=='unit']==[rid+'.empty.'+k for k in cases])
 report=[]
 for mode in cases:
  u=rid+'.empty.'+mode
  rows=[r for r in events if r['unit']==u]
  def items(e):return [x for x in rows if x['event']==e]
  def one(e):
   x,=items(e);return x
  first=one('unit');last=one('sealed');empty=one('tree_empty')
  D=first['deadline'];T=first['start']
  req(D==min(first['parent_limit'],first['outer'],begin['stage_limit'],begin['total_limit']))
  req(D-T==(13 if mode=='short' else 120)*10**9)
  req(T<=first['ns']<empty['ns']<=last['ns']<D)
  req(h(read(pr+mode+'/stderr.txt'))==empty['stderr_sha']==h(b''))
  req(one('armed')['flags'] & 0x3800==0x2000)
  req(one('created_suspended')['seq']<one('assigned')['seq'])
  if mode in ('first_query','both_queries'):
   req(not items('resumed') and one('first_query_injected')['before_resume'])
   if mode=='both_queries':req(one('cleanup_query_injected')['after_termination'])
  else:req(one('assigned')['seq']<one('resumed')['seq'])
  if mode=='nul_denied':req(one('nul_denied_as_expected')['exception']=='PermissionError')
  ids={x['pid']:x['creation'] for x in items('created_suspended')+items('descendant')}
  down=one('census_before_check')
  req(down['ids']==empty['ids']==[] and down['processes']==empty['processes'])
  req(down['account']==empty['account'] and not empty['account']['active'] and empty['account']['bytes']==48)
  req(len(ids)==len(empty['processes'])==empty['account']['total'])
  req(set(ids)==set(down['registered']) and {x['pid']:x['created'] for x in empty['processes']}==ids)
  req(len(ids)==len(items('handle_exit')))
  if mode in ('abort_tree','normal_tree','short','tree'):
   req(len(ids)==2 and one('ready_from_worker')['ready'])
   req(set(items('tree_check')[-1]['ids'])==set(ids))
  else:req(len(ids)==1)
  req(down['at_ns']<=empty['confirmed_ns']<=empty['ns'])
  req(all(x['observed_ns']<=down['at_ns'] and x['exit']!=259 for x in empty['processes']))
  request=None
  if mode not in ('test','nul_denied','normal_tree'):
   s,=empty['termination'];request=s['request_ns']
   req(one('termination_issued')['request_ns']==request and s['result']==1 and s['winerr']==0)
   req(T<=request<=s['api_return_ns']<=empty['confirmed_ns']<=D)
   if mode in ('short','tree'):
    req(s['reason']=='watchdog' and first['due']<=request<=D-5_000_000_000)
   else:req(s['reason']=='exception')
   if not mode.startswith('fault_'):req(all(x['exit']==123 for x in empty['processes']))
  else:req(not empty['termination'] and all(x['exit']==0 for x in empty['processes']))
  if mode.startswith('fault_'):
   _,step,defect=mode.split('_')
   fail=one('injected_failure')
   req(fail['step']==step and fail['fault']==defect and not fail['permit_sent'] and not fail['subsequent_permit'])
   req(empty['starts']==(2 if step=='return' else 0) and empty['returns']==0)
   req(not one('fault_guard_verified')['next_permit'])
   req(not any(z['seq']>fail['seq'] for z in items('native_start')+items('reserve')))
  if mode=='test':
   plan=[(k,str(i)) for i in range(8) for k in ('lower_closed','planar_inverse','proxy_from_points')]+[('analytic_state','LR'),('n16_inverse','L'),('n16_inverse','R'),('n16_proxy','L'),('n16_proxy','R'),('assemble','LR'),('bound','LR')]
   req([(x['kind'],x['tag']) for x in items('native_start')]==plan)
   req(empty['starts']==empty['returns']==len(items('reserve'))==31)
   stack=[];reserved={}
   for x in rows:
    e=x['event'];oid=x['op_id']
    if e in ('reserve','return'):
     req(h(read(pr+mode+'/'+e+'_'+oid+'.json'))==x['durable_sha'])
    if e=='reserve':
     req(x['parent']==(stack[-1] if stack else u) and oid not in reserved)
     req(x['before']==31-len(reserved)==x['after']+1)
     reserved[oid]=x['input_sha']
    elif e=='native_start':
     req(x['input_sha']==reserved[oid]);stack.append(oid)
    elif e=='return':req(stack.pop()==oid and x['output_sha'])
   req(not stack and len(reserved)==31)
   req(all(x['delta']==0 for x in items('body_blocked')))
   req({'unwrapped','alias','reflect','fifth','extra_proxy','wrong side','cache_alias','import old.poses'}<={x['why'] for x in items('body_blocked')})
   req({'quota','replay'}<={x['reason'] for x in items('blocked')})
   b=read(pr+mode+'/raw_dry.json')
   req(h(b)==one('raw_durable')['output_sha']==one('raw_preserved')['output_sha'])
   req(json.loads(b)==dict(normal=['left','right'],passed=False))
  report.append(dict(mode=mode,unit=u,seq=[first['seq'],last['seq']],start=T,deadline=D,due=first['due'],request=request,confirmed=empty['confirmed_ns'],sealed=last['ns'],processes=empty['processes'],left_ns=D-empty['confirmed_ns'],active=empty['account']['active'],starts=empty['starts'],returned=empty['returns']))
 return dict(version=ver,run=rid,sha=begin['freeze_sha'],journal=h(read(pr+'journal.jsonl')),head=head,events=len(events),cases=cases,report=report,all_passed=True,elapsed_ns=close['after_flush_ns']-begin['start'])
if __name__=='__main__':
 if len(sys.argv)>1:
  with zipfile.ZipFile(sys.argv[1]) as z:
   m=json.loads(z.read('manifest.json'))
   req(set(m)|{'manifest.json'}==set(z.namelist()) and len(m)+1==len(z.namelist()))
   for n,v in m.items():req(h(z.read(n))==v['sha256'] and len(z.read(n))==v['bytes'])
   read=z.read
   gate=json.loads(read('release.json'))
   req(inspect(read,gate['version'],gate['run'])==gate)
   a=inspect(read,gate['version'],'formal')
   req(a['sha']==gate['sha'])
   req(a==json.loads(read('verified.json')))
   print(len(m),'members, debug and formal verified',a['events'],len(a['cases']))
 else:
  root=Path(__file__).resolve().parent
  read=lambda n:(root/n).read_bytes()
  gate=(root/'release.json')
  formal=gate.exists()
  if not formal:ver,rid='v2','debug02'
  else:ver,rid=json.loads(gate.read_bytes())['version'],'formal'
  obj=inspect(read,ver,rid)
  path=root/('verified.json' if formal else 'release.json')
  with path.open('xb') as f:f.write(json.dumps(obj,indent=2).encode())
  print('OK',rid,obj['events'],obj['elapsed_ns'],obj['sha'])
