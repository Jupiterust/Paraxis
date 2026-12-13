import time
clock=time.perf_counter_ns
origin=clock()
import json,hashlib,subprocess,sys,ctypes as ct,threading,queue,os,traceback,datetime
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import ports
assert __debug__ and sys.flags.isolated
ns=10**9
run=here/'run01'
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
prev='0'*64;seq=0;stage=0;phase=origin
deadline=origin+900*ns
guard=6*ns
counts={};slots=[];passed=[];tests=[];active='G0'
def log(evt,**kw):
 global prev,seq
 seq+=1
 r=dict(seq=seq,previous=prev,ns=clock(),phase=stage,scope=active,event=evt,deadline=deadline,**kw)
 b=bytesof(r)+b'\n'
 with S.open('ab+') as g:
  pos=g.tell();g.write(b);g.flush();os.fsync(g.fileno());g.seek(pos)
  assert g.read()==b
 prev=sh(b)
log('begin',start=origin,wall=datetime.datetime.now(datetime.timezone.utc).isoformat(),total=origin+2700*ns)
cfg=json.loads((here/'lock.json').read_bytes())
def checklock():
 for path,h in cfg['dependencies'].items():assert sh(Path(path).read_bytes())==h,path
kernel=ct.WinDLL('kernel32',use_last_error=True)
def win(name,rest,*args):
 f=getattr(kernel,name);f.argtypes=list(args);f.restype=rest
 return f
P=ct.c_void_p;I=ct.c_uint32
create=win('CreateJobObjectW',P,P,P)
query=win('QueryInformationJobObject',I,P,I,P,I,P)
assign=win('AssignProcessToJobObject',I,P,P)
setinfo=win('SetInformationJobObject',I,P,I,P,I)
close=win('CloseHandle',I,P)
kill=win('TerminateJobObject',I,P,I)
openproc=win('OpenProcess',P,I,I,I)
gettime=win('GetProcessTimes',I,P,P,P,P,P)
exitcode=win('GetExitCodeProcess',I,P,P)
resume=ct.WinDLL('ntdll').NtResumeProcess
resume.argtypes=[P];resume.restype=ct.c_long
def require(x):
 if not x:raise ct.WinError(ct.get_last_error())
def nproc(job):
 a=ct.create_string_buffer(64)
 require(query(job,1,a,64,None))
 return int.from_bytes(a.raw[40:44],'little')
def birth(h):
 t=[ct.c_ulonglong() for _ in range(4)]
 require(gettime(h,*[ct.byref(x) for x in t]))
 return t[0].value
def execunit(mode,ix=None):
 global guard,deadline,active
 begin=clock()
 dry=mode in ('test','tree','short')
 tag=('K%02d'%ix if ix is not None else mode)
 active=tag
 key='R6/O7P7-N16/W0/F0-F1/v1/51/'+tag if ix is not None else tag
 folder=run/tag
 deadline=min(phase+[900,1800][stage]*ns,origin+2700*ns,begin+({'tree':120,'short':12,'test':120,'G1':120}.get(mode,900))*ns)
 if clock()+guard>=deadline:raise TimeoutError('before unit')
 if ix is not None:
  assert stage==1 and ix==[0,8,1,2,3,4,5,6,7][len(passed)] and ix not in slots
  slots.append(ix)
 folder.mkdir()
 token=tag+'-01'
 info=dict(slot=token,key=key,index=ix,dry=dry,mode=mode)
 if mode=='G0':info.update(cfg['source'])
 if mode=='G1':
  f=run/'G0/context.json'
  info.update(input=str(f),payload=approved_context)
 log('reserve_slot' if ix is not None else 'unit',id=token,key=key,start=begin,dry=dry,input_sha256=sh(bytesof(info)),guard=guard)
 q=queue.Queue();stack=[];reserved={};started=set();ended=set()
 halt=threading.Event();killtime=[];children={};gchild=False;end=False;success=False
 job=create(None,None);require(job)
 ext=ct.create_string_buffer(144);ct.c_uint32.from_buffer(ext,16).value=0x2000
 require(setinfo(job,9,ext,144))
 def watchdog():
  if not halt.wait(max(0,(deadline-guard-clock())/ns)):
   killtime.append(clock());kill(job,123)
 def reader():
  try:
   for line in proc.stdout:q.put(json.loads(line))
  finally:q.put(None)
 proc=None;err=(folder/'stderr.txt').open('xb')
 timers=None
 def refused(reason,data):
  log('blocked',reason=reason,detail=data)
  assert mode=='test','attempted '+reason
  return False
 def handle(w):
  nonlocal gchild,end
  op=w.pop('op')
  if op=='reserve':
   j=len(reserved)
   if mode not in ('test','G1') or j>=31 or (w['kind'],w['tag'])!=ports.plan()[j] or w['ix']!=j or w['physical']!=key or w['slot']!=token or w['outer']!=(stack[-1] if stack else token) or (len(stack)!=int(w['kind'] in ['planar_inverse','proxy_from_points'])):
    return refused('quota/key/order',w)
   cid=token+'.%02d'%(j+1)
   log('reserve_child',id=cid,**w)
   reserved[cid]=w
   if not dry: counts[w['kind']]=counts.get(w['kind'],0)+1
   return cid
  if op=='start':
   cid=w['ticket']
   if cid not in reserved or cid in started or w['h']!=reserved[cid]['h']:return refused('invalid/replay',w)
   log('native_start',**w);started.add(cid);stack.append(cid);return cid
  if op=='return':
   cid=w['ticket']
   assert stack and stack.pop()==cid and cid not in ended
   ended.add(cid);log('native_return',**w);return cid
  if op=='save':
   name=w['name'];data=w['data'];b=bytesof(data);h=sh(b)
   assert name.isidentifier() and h==w['sha']
   put(folder/(name+'.json'),b);log('committed',file=name,sha=h,bytes=len(b))
   return h
  if op=='grandchild':
   assert mode in ('short','tree')
   h=openproc(0x1000,0,w['pid']);require(h)
   children[w['pid']]=h
   assert nproc(job)==2
   gchild=True;log('descendant',pid=w['pid'],creation=birth(h),count=2);return True
  if op=='fault':
   assert mode=='test'
   x=w['fault'];b=b'not a permit'
   try:
    if x=='lost':
     a,b=os.pipe();os.close(b)
     with os.fdopen(a,'rb') as stream:
      if not stream.read(1):raise ConnectionError('channel lost')
    if x=='collision':dict(kind='A',**{'kind':'B'})
    put(folder/(x+'.mock'),b,x)
   except (OSError,TypeError):
    log('fault_closed',fault=x,granted=False)
    return 'rejected'
   raise RuntimeError('fault not trapped')
  if op=='dryraw':
   assert json.loads((folder/'raw_dry.json').read_bytes())==dict(normal=['left','right'],passed=False)
   log('dry_raw_locked');return 'locked'
  if op=='failure':
   log('failure',**w);raise RuntimeError(w['error'])
  if op=='end':
   assert not stack and len(reserved)==w['count']==(0 if mode=='G0' else 31)
   assert set(reserved)==started==ended
   end=True;return True
  raise ValueError(op)
 try:
  assert clock()+guard<deadline
  proc=subprocess.Popen([sys.executable,'-I','-B','-X','utf8',str(here/'worker.py')],creationflags=0x08000004,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
  ph=int(proc._handle)
  if not assign(job,ph):
   proc.kill();raise ct.WinError(ct.get_last_error())
  assert nproc(job)==1
  log('assigned_suspended',pid=proc.pid,creation=birth(ph),handle_count=1)
  timers=threading.Thread(target=watchdog,daemon=True);timers.start()
  threading.Thread(target=reader,daemon=True).start()
  if ix is not None:log('slot_start',id=token)
  assert resume(ph)==0
  def send(v):proc.stdin.write(bytesof(v)+b'\n');proc.stdin.flush()
  send(info)
  while True:
   item=q.get(timeout=max(.01,(deadline-clock())/ns))
   if item is None:break
   send(handle(item))
  proc.wait(timeout=max(.1,(deadline-clock())/ns))
  if mode in ('tree','short'):assert killtime and gchild and proc.returncode!=0
  else:
   assert end and proc.returncode==0 and not killtime,(proc.returncode,(folder/'stderr.txt').read_bytes()[-2000:])
  success=True
 finally:
  halt.set()
  if timers:timers.join()
  if nproc(job):
   if not killtime:killtime.append(clock())
   require(kill(job,123))
  while nproc(job)>0:time.sleep(.002)
  confirmed=clock()
  if proc:proc.wait()
  ec={}
  for pid,h in children.items():
   status=I();require(exitcode(h,ct.byref(status)));ec[pid]=status.value;close(h)
  close(job);err.close()
  log('tree_empty',pid=proc.pid if proc else None,code=proc.returncode if proc else None,child_codes=ec,termination=killtime,confirmed_ns=confirmed,elapsed_ns=confirmed-begin,success=success,started=len(started),returned=len(ended))
  assert confirmed<=deadline
 if mode in ('tree','short'):
  guard=max(guard,confirmed-killtime[0]+ns)
  assert ec and all(code!=259 for code in ec.values())
 if mode=='G1':
  assert json.loads((folder/'verdict.json').read_bytes())['passed']
  passed.append(ix)
 if dry:tests.append(mode)
 log('sealed',id=token,ns_used=clock()-begin)
 assert clock()<deadline
 print('PASS',tag,(clock()-begin)/ns,flush=True)

def ledger():
 return dict(real=counts,slots=slots,passed=passed,tests=tests,math=[12530,24000],remaining=11470,roots=0,LP=0,G2=0,S=0,J=0,CAD=0,clock_start=origin,phase_start=phase,ns=clock(),head=prev)
try:
 checklock()
 log('lock_verified',sha=sh((here/'lock.json').read_bytes()),JP=cfg['auth'],N='N-A')
 execunit('test')
 execunit('short')
 execunit('tree')
 assert len(tests)==3
 log('dry_accepted',guard_ns=guard)
 execunit('G0')
 assert json.loads((run/'G0/G0.json').read_bytes())['K00']=='K'
 approved_context=sh((run/'G0/context.json').read_bytes())
 checklock()
 log('G0_release',seconds=(clock()-origin)/ns,approved_context=approved_context)
 phase=clock()
 assert phase<=origin+900*ns
 stage=1
 deadline=min(origin+2700*ns,phase+1800*ns)
 for ix in [0,8,1,2,3,4,5,6,7]:
  execunit('G1',ix)
 assert len(passed)==9 and sum(counts.values())==279
 active='seal'
 deadline=min(origin+2700*ns,phase+1800*ns)
 checklock()
 summary=[]
 for k in range(9):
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
