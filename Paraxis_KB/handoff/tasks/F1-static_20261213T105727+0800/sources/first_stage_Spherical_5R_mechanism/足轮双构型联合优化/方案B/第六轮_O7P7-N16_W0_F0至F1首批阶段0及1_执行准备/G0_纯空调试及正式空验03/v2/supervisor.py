import time
now=time.perf_counter_ns
t0=now()
import ctypes,sys,os,json,hashlib,threading,queue,datetime,traceback
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import ports as pt
from jobguard import Guard
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
rid=sys.argv[1]
assert rid=='formal' or (rid.startswith('debug') and rid[5:].isdigit())
formal=rid=='formal'
run=here.parent/rid if formal else here/rid;run.mkdir(exist_ok=False)
ns=10**9
carry=90*ns
epoch=here.parent/'clock.json'
if not epoch.exists():
 assert rid=='debug01'
 with epoch.open('xb') as f:
  f.write(pt.enc(dict(start=t0,carry_ns=carry,wall=datetime.datetime.now(datetime.timezone.utc).isoformat())));f.flush();os.fsync(f.fileno())
base=json.loads(epoch.read_bytes())['start']
assert t0>=base
g0=base+900*ns-carry
all_d=base+2700*ns-carry
guard=7*ns
sh=lambda b:hashlib.sha256(b).hexdigest()
manifest=(here/'freeze.json').read_bytes()
cfg=json.loads(manifest)
sha=sh(manifest)
logfile=run/'journal.jsonl'
previous='0'*64;seq=0;passed=[]
key='EMPTY/G0';slot=rid;start=t0;deadline=g0;unit_hash=sha
lock=threading.Lock()
def log(event,**data):
 with lock:write_event(event,**data)
def write_event(event,**data):
 global previous,seq
 seq+=1
 row=dict(version='G0-empty03',program=cfg['files']['supervisor.py'],run=rid,scope=key,unit=slot,seq=seq,previous=previous,event=event,ns=now(),deadline=deadline,origin=t0,stage_limit=g0,total_limit=all_d,parent=slot,op_id='e%d'%seq,side='-',turn=None,kind='supervision',input_sha=unit_hash,output_sha=None,before=None,after=None,code=event)
 row.update(data)
 b=pt.enc(row)+b'\n'
 with logfile.open('ab+') as f:
  pos=f.tell();f.write(b);f.flush();os.fsync(f.fileno());f.seek(pos);assert f.read()==b
 previous=sh(b)
def save(p,b,inject=''):
 with p.open('xb') as f:
  if inject=='write':raise OSError('injected write failure')
  f.write(b[:-1] if inject=='truncated' else b);f.flush();os.fsync(f.fileno())
 val=p.read_bytes()
 if inject=='readback':val+=b'!'
 if val!=b:raise IOError('injected readback difference' if inject else 'readback difference')
def unit(mode):
 global key,slot,start,deadline,unit_hash,guard
 start=now();slot=rid+'.empty.'+mode;key='EMPTY/'+rid+'/'+mode
 parent_limit=min(g0,all_d,start+13*ns if mode=='short' else g0)
 deadline=min(parent_limit,start+120*ns)
 due=deadline-guard
 assert start+5*ns<due and mode not in passed
 info=dict(dry=True,key=key,slot=slot,mode=mode,allow={k:v for k,v in cfg['files'].items() if k.startswith('entries/') or k=='ports.py'})
 unit_hash=pt.digest(info)
 folder=run/mode;folder.mkdir()
 log('unit',start=start,parent_limit=parent_limit,outer=start+120*ns,due=due,guard=guard,parent=rid,op_id=slot,before=1,after=0)
 tree=Guard(deadline,log)
 test=mode=='test'
 fault=mode.startswith('fault_')
 timeout=mode in ('short','tree')
 expected=mode in ('first_query','both_queries','abort_tree')
 if fault:_,point,defect=mode.split('_')
 tickets={};stack=[];started=set();ended=set();denied=[]
 failure=None;stop=None;rc=None;tid=None;child=False;finish=False
 stderr=(folder/'stderr.txt').open('xb');events=queue.Queue()
 def receive():
  try:
   for line in proc.stdout:events.put(json.loads(line))
  except BaseException as exc:events.put(exc)
  finally:events.put(None)
 def respond(y):
  proc.stdin.write(pt.enc(y)+b'\n');proc.stdin.flush()
 def commit(phase,rec):
  nonlocal stop
  inject=defect if fault and point==phase else ''
  b=pt.enc(rec)
  target=folder/(phase+'_'+rec['op_id']+'.json')
  try:
   if inject=='collision':dict(kind='duplicate',**{'kind':'x'})
   save(target,b,inject)
   log(phase,**rec,durable_sha=sh(b))
   if inject=='lost':
    proc.stdin.close()
    raise EOFError('IPC closed before ack')
  except (TypeError,IOError,EOFError) as exc:
   if not inject:raise
   if inject=='collision':assert type(exc)==TypeError and 'kind' in str(exc)
   elif inject=='lost':assert type(exc)==EOFError and proc.stdin.closed
   else:assert 'injected' in str(exc)
   stop='fault_'+phase+'_'+inject
   log('injected_failure',step=phase,reason=repr(exc),fault=inject,permit_sent=False,subsequent_permit=False,artifact=target.name,persisted=sh(target.read_bytes()) if target.exists() else None)
   return False
  assert not inject
  return True
 def reject(why,data):
  assert test
  denied.append(why)
  log('blocked',reason=why,attempt=data,code='DENY')
  return False
 def handle(q):
  nonlocal child,finish,tid
  assert q.pop('pid')==proc.pid and not finish
  thread=q.pop('tid')
  if tid is None:tid=thread
  assert thread==tid
  op=q.pop('op')
  if op=='reproduction':
   assert mode=='nul_denied' and q['exception']=='PermissionError' and q['device']==os.devnull
   log('nul_denied_as_expected',**q);return True
  if op=='child':
   assert q['ready'] and mode in ('abort_tree','short','tree','normal_tree')
   log('ready_from_worker',**q)
   tree.child(q['child']);child=True;return True
  if op=='imports':
   assert set(q['modules'])=={'ports','geometry_ops','legacy_terms','proof'}
   for path in q['modules'].values():
    assert os.path.normcase(path) in {os.path.normcase(str(here/k)) for k in info['allow']}
   log('imports',**q,approved=info['allow']);return True
  if op=='reserve':
   j=len(tickets)
   if j>=len(pt.plan()):return reject('quota',q)
   kind,tag=pt.plan()[j];outer=stack[-1] if stack else slot
   if q!=pt.request(kind,tag,j,key,slot,outer) or len(stack)!=int(kind in ('planar_inverse','proxy_from_points')):return reject('order/key/hash/parent/limit',q)
   token=slot+'.%02d'%(j+1)
   rec=dict(op_id=token,kind=kind,parent=outer,tag=tag,side=tag if tag in ('L','R') else 'LR',turn=int(tag)//2+1 if tag.isdigit() else None,input_sha=q['h'],before=31-j,after=30-j,worker_pid=proc.pid,thread=tid)
   if not commit('reserve',rec):return False
   tickets[token]=rec
   return token
  if op=='start':
   token=q['ticket']
   if token not in tickets or token in started or q['h']!=tickets[token]['input_sha']:return reject('replay',q)
   log('native_start',**tickets[token]);started.add(token);stack.append(token);return token
  if op=='return':
   token=q['ticket'];r=tickets[token]
   assert stack[-1]==token and token not in ended and q['h']==pt.digest([token,r['kind'],r['tag'],{}])
   if not commit('return',dict(r,output_sha=q['h'])):return False
   stack.pop();ended.add(token)
   return token
  if op=='denied':
   assert test and q['delta']==0
   log('body_blocked',**q);return True
  if op=='save':
   assert test and q['data']==dict(normal=['left','right'],passed=False) and pt.digest(q['data'])==q['h']
   save(folder/'raw_dry.json',pt.enc(q['data']));log('raw_durable',output_sha=q['h']);return True
  if op=='readback':
   b=(folder/'raw_dry.json').read_bytes();assert sh(b)==q['h'] and json.loads(b)==dict(normal=['left','right'],passed=False)
   log('raw_preserved',passed=False,output_sha=sh(b));return True
  if op=='end':
   assert not stack and set(tickets)==started==ended and len(ended)==q['count']==(31 if test else 0)
   if test:assert [tuple(x) for x in q['body']]==pt.plan() and 'replay' in denied and 'quota' in denied
   log('end',data=q);finish=True;return True
  raise ValueError(op)
 try:
  tree.arm(due)
  proc=tree.spawn(here/'worker.py',stderr)
  if mode in ('first_query','both_queries'):
   # Simulate the old fault at precisely the initial census, before resume.
   try:raise ctypes.WinError(24)
   except OSError as injected:
    assert injected.winerror==24
    stop='first_query';log('first_query_injected',before_resume=True,winerr=24)
  else:
   tree.verify()
   reader=threading.Thread(target=receive,daemon=True);reader.start()
   tree.launch()
   respond(info)
   while True:
    msg=events.get(timeout=max(.001,(deadline-now())/ns))
    if msg is None:break
    if isinstance(msg,BaseException):raise msg
    if now()>=due:raise TimeoutError('late request')
    reply=handle(msg)
    if stop:break
    if mode=='abort_tree' and child:
     stop='abort_tree';break
    if now()>=due:raise TimeoutError('late permit')
    respond(reply)
   if not stop:
    rc=proc.wait(timeout=max(.001,(deadline-now())/ns))
    if timeout:assert tree.sent and child and rc==123
    else:assert finish and rc==0 and not tree.sent
 except BaseException:
  failure=traceback.format_exc()
 finally:
  if failure:log('original_exception',detail=failure)
  try:
   evidence=tree.finish(bool(failure or stop),mode=='both_queries')
  except BaseException:
   log('cleanup_failure',detail=traceback.format_exc(),primary=failure,sent=tree.sent)
   raise
  finally:stderr.close()
  log('tree_empty',**evidence,stop=stop,error=failure,starts=len(started),returns=len(ended),worker_rc=tree.p.returncode if tree.p else None,stderr_sha=sh((folder/'stderr.txt').read_bytes()))
 if failure:raise RuntimeError(failure)
 assert evidence['confirmed_ns']<=deadline and now()<deadline
 assert not (folder/'stderr.txt').stat().st_size
 assert len(evidence['processes'])==(2 if child else 1)
 assert bool(stop)==(fault or expected)
 assert bool(evidence['termination'])==(expected or fault or timeout)
 if fault:
  # First return belongs to planar_inverse nested inside lower_closed.
  expected_stack=[slot+'.01',slot+'.02'] if point=='return' else []
  assert stop==mode and list(tickets)==expected_stack and stack==expected_stack and started==set(expected_stack) and not ended
  assert [(r['kind'],r['tag']) for r in tickets.values()]==pt.plan()[:len(expected_stack)]
  log('fault_guard_verified',in_flight=stack,acknowledged=len(ended),next_permit=False,step=point,defect=defect)
 if expected or timeout:
  assert all(p['exit']==123 for p in evidence['processes'])
 if timeout:
  sent,=evidence['termination']
  assert sent['reason']=='watchdog' and sent['result'] and due<=sent['request_ns']<=deadline-5*ns
  guard=max(guard,evidence['confirmed_ns']-sent['request_ns']+ns)
 if mode=='normal_tree':assert child and all(p['exit']==0 for p in evidence['processes'])
 if mode=='both_queries':assert evidence['second']
 log('sealed',status='expected interruption' if expected or timeout or fault else 'normal',elapsed_ns=now()-start,blocked=len(denied))
 assert now()<deadline
 passed.append(mode)
cases=['nul_denied','first_query','both_queries','abort_tree','test']+['fault_'+x+'_'+y for x in ('reserve','return') for y in ('write','truncated','readback','collision','lost')]+['normal_tree','short','tree']
try:
 log('begin',start=t0,wall=datetime.datetime.now(datetime.timezone.utc).isoformat(),authorization=cfg['JP'],carry_ns=carry,clock_start=base,old_snapshot_ns=[378032000,201832500],extra_ns=carry-579864500,freeze_sha=sha,planned=cases)
 for k,v in cfg['files'].items():assert sh((here/k).read_bytes())==v
 assert sh(Path(sys.executable).read_bytes())==cfg['interpreter']
 for name,h in cfg['history'].items():assert sh(Path(name).read_bytes())==h
 assert sha and cfg['dry_only'] and now()<g0
 if formal:
  admit=json.loads((here.parent/'release.json').read_bytes())
  assert admit['sha']==sha and admit['all_passed'] and admit['cases']==cases
  record=here.parent/admit['version']/admit['run']
  assert sh((record/'journal.jsonl').read_bytes())==admit['journal']
  assert json.loads((record/'empty_result.json').read_bytes())['passed']==cases
  assert json.loads((here.parent/'clock.json').read_bytes())['start']==base
  log('debug_gate',decision=admit)
 log('verified',files=cfg['files'],old=cfg['history'],interpreter=cfg['interpreter'])
 for mode in cases:
  unit(mode)
  print('PASS',mode,'elapsed',round((now()-t0)/ns,4),flush=True)
 assert passed==cases
 key='EMPTY/G0';slot=rid;deadline=g0;unit_hash=sha
 for k,v in cfg['files'].items():assert sh((here/k).read_bytes())==v
 log('dry_complete',passed=passed,guard=guard,real_authorized=False)
except BaseException:
 reason=traceback.format_exc()
 log('stopped',reason=reason)
 print(reason,flush=True)
else:reason=None
result=dict(passed=passed,stop=reason,previous=previous,real_slots=[],real_primitives=[],LP=0,roots=0,CAD=0,total=12530,remaining=11470,origin=t0,carry_ns=carry,ns=now(),deadline=g0,G0_release=False,scope='EMPTY ONLY')
file=run/'empty_result.json'
save(file,pt.enc(result))
log('final',output_sha=sh(file.read_bytes()),passed_empty=reason is None,used_ns=now()-t0,real=False)
assert now()<g0
save(run/'close.json',pt.enc(dict(final_hash=previous,after_flush_ns=now(),clock_start=base,carry=carry,stage_deadline=g0,formal=formal)))
assert now()<g0
if reason:sys.exit(1)
