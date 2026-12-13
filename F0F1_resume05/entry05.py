import time
clock=time.perf_counter_ns
origin=clock()
import json,hashlib,subprocess,sys,ctypes as ct,threading,queue,os,traceback,datetime
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import ports,jobguard,base64,struct,zipfile,csv
assert __debug__ and sys.flags.isolated
ns=10**9
run=here/'run'
run.mkdir(exist_ok=False)
S=run/'journal.jsonl'
sh=lambda b:hashlib.sha256(b).hexdigest()
def bytesof(x):return ports.encode(x).encode()
def put(p,b,fail=''):
 if fail=='write':raise IOError('simulated write')
 with p.open('xb') as f:
  f.write(b[:-2] if fail=='truncated' else b);f.flush();os.fsync(f.fileno())
 if fail=='readback' or p.read_bytes()!=b:raise IOError('readback')
def publish(p,x):put(p,bytesof(x))
prev='0'*64;seq=0;stage=1;phase=origin
deadline=origin+1790*ns
guard=7*ns
counts={};slots=[];passed=[];tests=[];active='G1'
def log(evt,**kw):
 global prev,seq
 seq+=1
 r=dict(batch='F0F1_resume05',version='V1.0+JP-resume05',program_lock=sys.argv[1],seq=seq,previous=prev,ns=clock(),phase=stage,scope=active,event=evt,deadline=deadline,**kw)
 b=bytesof(r)+b'\n'
 with S.open('ab+') as g:
  pos=g.tell();g.write(b);g.flush();os.fsync(g.fileno());g.seek(pos)
  assert g.read()==b
 prev=sh(b)
log('begin',start=origin,wall=datetime.datetime.now(datetime.timezone.utc).isoformat(),total=origin+1790*ns)
assert sys.dont_write_bytecode and sys.flags.no_site
assert sh((here/'entry05.json').read_bytes())==sys.argv[1]
cfg=json.loads((here/'entry05.json').read_bytes())
def checklock():
 for path,h in cfg['dependencies'].items():assert sh(Path(path).read_bytes())==h,path
def execunit(mode,ix=None):
 global guard,deadline,active
 begin=clock()
 dry=mode in ('test','tree','short')
 tag=('K%02d'%ix if ix is not None else mode)
 active=tag
 key='R6/O7P7-N16/W0/F0-F1/v1/51/'+tag if ix is not None else tag
 folder=run/tag
 deadline=min(phase+1790*ns,origin+1790*ns,begin+({'tree':120,'short':12,'test':120,'G1':120}.get(mode,800))*ns)
 if clock()+guard>=deadline:raise TimeoutError('before unit')
 if ix is not None:
  assert stage==1 and ix==[0,8,1,2,3,4,5,6,7][len(passed)] and ix not in slots and ix not in passed
  if ix!=0:slots.append(ix)
 folder.mkdir()
 token=tag+'-05'
 info=dict(due=deadline-guard,slot=token,key=key,index=ix,dry=dry,mode=mode)
 if mode=='G0':info.update(cfg['source'])
 if mode=='G1':
  f=Path(cfg['context'])
  if ix==0:info.update(history=cfg['history'],prior=cfg['prior'],old_argument_hash=cfg['old_argument_hash'])
  info.update(input=str(f),payload=approved_context)
 publish(folder/'input.json',info)
 log('reserve_recertification' if ix==0 else 'reserve_slot' if ix is not None else 'unit',id=token,key=key,start=begin,dry=dry,before=(1 if ix==0 else 9-len(slots) if ix is not None else None),after=(0 if ix==0 else 8-len(slots) if ix is not None else None),input_sha256=sh(bytesof(info)),guard=guard)
 plan=[('bound','LR')] if ix==0 else ports.plan()
 cap=len(plan)
 q=queue.Queue();stack=[];reserved={};started=set();ended=set()
 entered=set()
 gchild=False;end=False;success=False;proc=None
 def emit(evt,**data):log(evt,record=data)
 g=jobguard.Guard(deadline,emit,guard)
 err=(folder/'stderr.txt').open('xb')
 def reader():
  try:
   for line in proc.stdout:q.put(json.loads(line))
  except BaseException as exc:q.put(exc)
  finally:q.put(None)
 def refused(reason,data):
  log('blocked',reason=reason,detail=data)
  assert mode=='test','attempted '+reason
  return False
 def handle(w):
  nonlocal gchild,end
  op=w.pop('op')
  if op=='reserve':
   j=len(reserved)
   if mode not in ('test','G1') or j>=cap or (w['kind'],w['tag'])!=plan[j] or w['ix']!=j or w['physical']!=key or w['slot']!=token or w['outer']!=(stack[-1] if stack else token) or (len(stack)!=int(w['kind'] in ['planar_inverse','proxy_from_points'])):
    return refused('quota/key/order',w)
   cid=token+'.%02d'%(j+1)
   assert len(w['h'])==64
   log('reserve_child',id=cid,before=cap-j,after=cap-j-1,**w)
   reserved[cid]=w
   if not dry: counts[w['kind']]=counts.get(w['kind'],0)+1
   return cid
  if op=='start':
   cid=w['ticket']
   if cid not in reserved or cid in started or w['h']!=reserved[cid]['h']:return refused('invalid/replay',w)
   log('native_start',**w);started.add(cid);stack.append(cid);return cid
  if op=='entered':
   cid=w['ticket']
   assert cid==stack[-1] and cid in started and cid not in entered and reserved[cid]['h']==w['h']
   entered.add(cid);log('native_entered',**w);return cid
  if op=='return':
   cid=w['ticket']
   assert stack and stack.pop()==cid and cid not in ended
   val=w.pop('data');assert cid in entered and w['h']==sh(bytesof(val))
   put(folder/(cid+'.return.json'),bytesof(val))
   ended.add(cid);log('native_return',**w);return cid
  if op=='save':
   name=w['name'];data=w['data'];b=bytesof(data);h=sh(b)
   assert name.isidentifier() and h==w['sha']
   if name=='derivatives':assert (folder/'original.json').exists()
   if name in ('imports','imports_final'):
    for modname,path in data.items():
     if not path or path.startswith('<'):continue
     src=str(Path(path).resolve())
     assert src in cfg['dependencies'] and sh(Path(src).read_bytes())==cfg['dependencies'][src],(modname,src)
   if w['blobs']:
    buf=bytearray();meta=[]
    for desc in w['blobs']:
     dat=base64.b64decode(desc.pop('binary'),validate=True)
     assert sh(dat)==desc['sha']
     desc.update(offset=len(buf),bytes=len(dat));buf.extend(dat);meta.append(desc)
    put(folder/(name+'.bin'),buf)
    publish(folder/(name+'.array.json'),dict(arrays=meta,sha=sh(buf),convention='C order, dtype.str byte order. SI world L,R unless explicitly local or mm/deg, refer to source and frozen physical axis map.'))
   put(folder/(name+'.json'),b);log('committed',file=name,sha=h,bytes=len(b))
   return h
  if op=='grandchild':
   assert mode in ('short','tree')
   g.child(w['pid'],proc.pid)
   gchild=True;return True
  if op=='fault':
   assert mode=='test'
   x=w['fault'];b=b'not a permit'
   try:
    if x=='lost':
     a,b=os.pipe();os.close(b)
     with os.fdopen(a,'rb') as stream:
      if not stream.read(1):raise ConnectionError('channel lost')
    if x=='collision':dict(kind='A',**{'kind':'B'})
    put(folder/(w['step']+'_'+x+'.mock'),b,x)
   except (OSError,TypeError):
    log('fault_closed',fault=x,step=w['step'],granted=False)
    return 'rejected'
   raise RuntimeError('fault not trapped')
  if op=='dryraw':
   assert json.loads((folder/'raw_dry.json').read_bytes())==dict(normal=['left','right'],passed=False)
   log('dry_raw_locked');return 'locked'
  if op=='failure':
   log('failure',**w);raise RuntimeError(w['error'])
  if op=='end':
   assert not stack and len(reserved)==w['count']==(0 if mode=='G0' else cap)
   assert set(reserved)==started==entered==ended
   end=True;return True
  raise ValueError(op)

 try:
  for f in here.glob('*.py'):assert sh(f.read_bytes())==cfg['dependencies'][str(f)]
  g.arm()
  proc=g.spawn(here/'worker.py',err)
  threading.Thread(target=reader,daemon=True).start()
  g.launch()
  if ix is not None:log('slot_start',id=token)
  def send(v):
   g.check()
   proc.stdin.write(bytesof(v)+b'\n');proc.stdin.flush()
  send(info)
  while True:
   item=q.get(timeout=max(.001,(deadline-clock())/ns))
   if item is None:break
   if isinstance(item,BaseException):raise item
   g.check()
   send(handle(item))
  proc.wait(timeout=max(.001,(deadline-clock())/ns))
  if mode in ('tree','short'):assert g.stop.is_set() and gchild and proc.returncode!=0
  else:
   assert end and proc.returncode==0 and not g.stop.is_set(),(proc.returncode,(folder/'stderr.txt').read_bytes()[-2000:])
  success=True
 finally:
  evidence=g.finish(not success)
  err.close()
  publish(folder/'exit.json',evidence)
  log('tree_end',id=token,proof=evidence,success=success,started=len(started),entered=len(entered),returned=len(ended))
  assert evidence['exit_proved'] and clock()<deadline
  assert not (folder/'stderr.txt').read_bytes()
 if mode in ('tree','short'):
  assert len(evidence['exits'])==2 and all(y['exit']!=0 for y in evidence['exits'])
  t=next(y[2] for y in evidence['receipts'] if y[0]=='job' and y[1]=='watchdog')
  guard=max(guard,evidence['confirmed_ns']-t+ns)
 else:
  assert not evidence['stopped'] and len(evidence['exits'])==1 and evidence['exits'][0]['exit']==0
  assert len(entered)==(0 if mode=='G0' else cap)
 if mode=='test':assert json.loads((folder/'test_pass.json').read_bytes())['passed']
 if mode=='G1':
  result=json.loads((folder/'verdict.json').read_bytes())
  bounds=json.loads((folder/'bounds.json').read_bytes())
  assert result['passed'] and bounds['passed'] and not bounds['issues']
  if ix==0:assert (folder/'prior_identity.json').exists() and not (folder/'original.json').exists()
  else:assert not json.loads((folder/'original.json').read_bytes())['passed']
  assert all(x['51'][0]>=0 for x in bounds['windows']) and len(bounds['windows'])==8
  assert len(list(folder.glob('*.return.json')))==cap
  for meta in folder.glob('*.array.json'):
   assert sh((folder/(meta.name[:-11]+'.bin')).read_bytes())==json.loads(meta.read_bytes())['sha']
  passed.append(ix)
 if dry:tests.append(mode)
 log('sealed',id=token,ns_used=clock()-begin,files={f.name:sh(f.read_bytes()) for f in folder.iterdir()})
 assert clock()<deadline
 print('PASS',tag,(clock()-begin)/ns,flush=True)

def ledger():
 return dict(recertification=0 in passed or "bound" in counts,real=counts,slots=slots,passed=passed,tests=tests,math=[12530,24000],remaining=11470,roots=0,LP=0,G2=0,S=0,J=0,CAD=0,clock_start=origin,phase_start=phase,ns=clock(),head=prev)
try:
 checklock()
 log('lock_verified',sha=sh((here/'entry05.json').read_bytes()),JP=cfg['auth'],N='N-A')
 assert sh(Path(cfg['task']).read_bytes())==cfg['task_sha']
 approved_context=cfg['context_sha']
 assert sh(Path(cfg['context']).read_bytes())==approved_context
 assert cfg['previous']['slots']==[0] and not cfg['previous']['passed']
 log('inherited',earlier=cfg['previous'],admission_sha=cfg['admission_sha'],prior_debit_s=10)
 for ix in cfg['authorized_order']:
  execunit('G1',ix)
 assert passed==cfg['authorized_order'] and sum(counts.values())==1+31*(len(passed)-1)
 active='seal'
 deadline=origin+1790*ns
 checklock()
 summary=[]
 for k in sorted(passed):
  folder=run/('K%02d'%k)
  summary.append(dict(k=k,**json.loads((folder/'verdict.json').read_bytes()),bounds=json.loads((folder/'bounds.json').read_bytes())))
 publish(run/'nodes.json',summary)
 log('final',account=ledger())
 publish(run/'success.json',ledger())
 assert clock()<=deadline
except BaseException:
 msg=traceback.format_exc()
 log('stopped',account=ledger(),reason=msg)
 publish(run/'stop.json',dict(account=ledger(),error=msg,at=active))
 print(msg,flush=True)
 sys.exit(1)
