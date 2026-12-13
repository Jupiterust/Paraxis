"""Review source, no CLI authorization. One writer. Caller must provide an independently
approved admission verifier and externally attested remaining clock account."""
from pathlib import Path
import sys,queue,threading,json,os,time,traceback
from protocol import demand,Kernel,Journal,enc,sha,store,clock,GUARD
from jobguard import Guard
ROOT=Path(__file__).resolve().parent
def serve(spec,approve,claim):
 start=clock()
 demand(__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode,'isolation')
 demand(spec['mode']=='EMPTY' and spec['key'].startswith('EMPTY/'),'sealed')
 demand(spec['child'] in ('normal','abort','timeout','none'),'child')
 demand(approve(spec) is True,'external signed manifest')
 ident={k:spec[k] for k in ('run','key','slot','mode','version','program')}
 D=min(spec['total'],spec['phase'],spec['parent_deadline'],start+120_000_000_000)
 lead=max(GUARD,spec['guard']);due=D-lead
 demand(clock()<due,'deadline')
 folder=Path(spec['folder']);folder.mkdir(exist_ok=False)
 files=spec['files']
 demand(sha((ROOT/'supervisor.py').read_bytes())==ident['program'],'parent')
 for name,x in files.items():
  path=(ROOT/name).resolve()
  demand(path.is_relative_to(ROOT) and sha(path.read_bytes())==x,'source')
 names=['protocol.py','ports.py','payload.py']+['empty/'+n+'.py' for n in ('proof','geometry_ops','legacy_terms')]
 for n in names+['jobguard.py','worker.py','supervisor.py']:demand(n in files,'missing dependency')
 j=Journal(folder,dict(ident,input_sha=sha(enc(spec))),D,spec['chain_tail'])
 errors=[];ev=None;k=None;err=None;rx=queue.Queue();g=Guard(D,j.emit,lead)
 def record(cat,exc):
  errors.append((cat,type(exc).__name__,clock()))
  try:errors.append((cat+' detail',traceback.format_exc(),clock()))
  except BaseException:pass
 def reply(value):
  b=enc(value)+b'\n'
  with g.mu:
   g.check()
   demand(len(b)<=4096,'oversized permit')
  # Worker also refuses after due. No blocking pipe writes under watchdog lock.
  proc.stdin.write(b);proc.stdin.flush()
 def get():
  g.check()
  msg=rx.get(timeout=max(.001,(due-clock())/1e9))
  if isinstance(msg,BaseException):raise msg
  demand(msg is not None,'IPC lost')
  return msg
 def read_pipe():
  try:
   for line in proc.stdout:rx.put(json.loads(line))
  except BaseException as exc:rx.put(exc)
  finally:rx.put(None)
 try:
  demand(claim(ident,sha(enc(spec)),D) is True,'single-use slot')
  j.emit('unit',start=start,due=due,guard=lead,before=1,after=0,dependencies=files)
  err=(folder/'stderr.txt').open('xb')
  g.arm(due)
  proc=g.spawn(ROOT/'worker.py',err)
  threading.Thread(target=read_pipe,daemon=True).start()
  g.launch()
  who=get()
  demand(who['pid']==proc.pid and type(who['tid'])==int and who['tid']>0,'identity')
  binding=dict(ident,pid=proc.pid,tid=who['tid'])
  k=Kernel(j,binding,g.fire,lead,1)
  k.begin()
  allowed={n:files[n] for n in names}
  reply(dict(binding=binding,key=spec['key'],due=due,read=allowed,mode=spec['mode'],child=spec['child']))
  loaded=False;child=False
  while True:
   msg=get();op=msg.pop('op')
   demand((msg.pop('pid'),msg.pop('tid'))==(proc.pid,who['tid']),'worker identity')
   if op=='loaded':
    demand(not loaded and msg['files']=={str((ROOT/n).resolve()).casefold():x for n,x in allowed.items()},'module set')
    j.emit('loaded',files=allowed);loaded=True;reply(True);continue
   demand(loaded,'load first')
   if op=='child':
    demand(not child and spec['child']!='none','child order')
    g.child(msg['child']);child=True
    if spec['child']=='abort':raise InterruptedError('tree challenge')
    reply(True);continue
   demand(child==(spec['child']!='none'),'child missing')
   if op=='raw':
    reply(k.save(msg['name'],msg['data']));continue
   if op=='end':
    demand(msg['count']==31,'end count')
    k.complete();reply(True);break
   demand(op in ('reserve','start','return','ack'),'operation')
   b=msg.pop('binding');reply(k.transition(op,b,**msg))
  demand(proc.wait(timeout=max(.001,(due-clock())/1e9))==0,'worker exit')
  demand(rx.get(timeout=1) is None,'late input')
 except BaseException as exc:
  record('execution',exc)
  if j.bad:errors.append(('journal failed',type(exc).__name__,clock()))
 finally:
  # No logging call can bypass this block, including errors raised in Journal.emit.
  try:ev=g.finish(bool(errors))
  except BaseException as exc:
   record('cleanup',exc)
   try:g.fire('fallback')
   except BaseException as x:record('fallback',x)
  try:
   if err:err.close()
   if g.p:
    for pipe in (g.p.stdin,g.p.stdout):
     if pipe and not pipe.closed:pipe.close()
  except BaseException as exc:record('pipe cleanup',exc)
  if k and not k.dead and (errors or not ev or ev['stopped'] or not ev['exit_proved']):
   try:k.fail(RuntimeError('failed shutdown'))
   except BaseException as exc:record('protocol seal',exc)
  try:
   demand(ev and ev['exit_proved'] and not g.errors,'exit proof')
  except BaseException as exc:record('unproved',exc)
  bundle=dict(errors=errors,root_state=k.stage if k else 'NO_KERNEL',evidence=ev,termination=g.receipts,exits=g.exits,census=g.evidence,
    guard_errors=g.errors,ledger_failed=j.bad,faults=k.faults if k else [],states=k.nodes if k else {})
  try:
   store(folder/'exit.json',enc(bundle))
   j.emit('tree_close',output_sha=sha(enc(bundle)),confirmed=bool(ev and ev['exit_proved']))
  except BaseException as exc:record('log',exc)
  if errors or j.bad or (k and k.dead) or g.stop.is_set() or clock()>=D:
   try:store(Path(spec['emergency'])/(sha(enc(ident))+'.json'),enc(bundle))
   except BaseException as exc:
    record('emergency',exc)
    try:os.write(2,repr(errors).encode('utf8','replace'))
    except BaseException:pass
   raise RuntimeError('CLOSED_FAILED',errors,g.errors)
 try:
  demand(k and k.stage=='CALLS_SEALED','completion')
  after=j.emit('sealed',used=dict(k.used))
  demand(after<D,'late write')
  store(folder/'after_flush.json',enc(dict(after_ns=after,head=j.head,deadline=D)))
  demand(clock()<D,'tail')
  return j.head
 except BaseException as exc:
  record('seal failed',exc)
  try:store(Path(spec['emergency'])/(sha(enc(ident))+'.tail.json'),enc(bundle))
  except BaseException as ex:record('emergency',ex)
  raise
