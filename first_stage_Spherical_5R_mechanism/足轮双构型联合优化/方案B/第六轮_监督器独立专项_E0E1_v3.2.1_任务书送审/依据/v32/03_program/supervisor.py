"""Review source, no CLI authorization. One writer. Caller must provide an independently
approved admission verifier and externally attested remaining clock account."""
from pathlib import Path
import subprocess,sys,queue,threading,json,os,time,traceback
from protocol import demand,Kernel,Journal,enc,sha,store,clock,GUARD,request,response
from jobguard import Guard
ROOT=Path(__file__).resolve().parent
def serve(spec,approve,claim):
 start=clock()
 demand(spec['runtime']==sys.version and spec['python']==sha(Path(sys.executable).read_bytes()),'interpreter')
 argv=[sys.executable,'-I','-S','-B','-c',
  'import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();sys.exit(0) if sys.stdin.buffer.read(1)==b"Q" else time.sleep(240)']
 demand(argv==spec['argv'],'child identity')
 demand(__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode,'isolation')
 demand(spec['mode']=='EMPTY' and spec['key'].startswith('EMPTY/'),'sealed')
 demand(spec['child'] in ('normal','none'),'child')
 demand(approve(spec) is True,'external signed manifest')
 ident={k:spec[k] for k in ('run','key','slot','mode','version','program')}
 demand(all(type(spec[n]) is int for n in ('unit_start','total','phase','parent_deadline','guard','unit_cap_ns')) and
        spec['unit_start']<=start and 0<spec['unit_cap_ns']<=120_000_000_000,'unit clock')
 D=min(spec['total'],spec['batch'],spec['phase'],spec['parent_deadline'],spec['unit_start']+spec['unit_cap_ns'])
 lead=max(GUARD,spec['guard']);due=D-lead
 demand(clock()<due,'deadline')
 folder=Path(spec['folder']);folder.mkdir(exist_ok=False)
 files=spec['files']
 demand(set(files)=={'protocol.py','ports.py','payload.py','jobguard.py','worker.py','supervisor.py','empty/geometry_ops.py','empty/legacy_terms.py','empty/proof.py'},'allowlist')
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
 demand(g.due==due and g.deadline==D,'one guard')
 def reply(value):
  generated=clock()
  b=enc(value)+b'\n'
  store(folder/('reply_%03d.bin'%value.get('seq',0)),b)
  with g.mu:
   g.check();checked=clock()
   demand(len(b)<=4096,'oversized permit')
  # Worker also refuses after due. No blocking pipe writes under watchdog lock.
  j.emit('prepared',generated=generated,checked=checked,message=sha(b))
  g.check();sent=clock()
  demand(sent<due and proc.stdin.write(b)==len(b),'partial write')
  proc.stdin.flush();done=clock()
  j.emit('write_return',message=sha(b),send_begin=sent,send_end=done)
  g.check()
  return sha(b),sent
 def observe(role,pid):
  # Wait until the independent owner holds an OS handle and verifies parentage.
  base=folder.parent
  store(base/(role+'.writing'),enc(dict(pid=pid,at=clock())))
  (base/(role+'.writing')).rename(base/(role+'.ready'))
  while not (base/(role+'.ok')).exists():
   g.check();time.sleep(.002)
  g.check()
  demand((base/(role+'.ok')).read_bytes()==enc(dict(pid=pid)),'outer ack')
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
  j.emit('unit',start=spec['unit_start'],supervisor_entered=start,due=due,guard=lead,before=1,after=0,dependencies=files)
  g.check()
  err=(folder/'stderr.txt').open('xb')
  g.arm()
  g.check()
  proc=g.spawn(ROOT/'worker.py',err)
  threading.Thread(target=read_pipe,daemon=True).start()
  g.launch()
  who=get()
  demand(set(who)=={'pid','tid'} and who['pid']==proc.pid and type(who['tid'])==int and who['tid']>0,'identity')
  j.emit('hello',who=who)
  binding=dict(ident,pid=proc.pid,tid=who['tid'])
  k=Kernel(j,binding,g.fire,lead,1)
  k.begin()
  allowed={n:files[n] for n in names}
  observe('worker',proc.pid)
  previous,last_send=reply(dict(capture=spec['capture'],argv=argv,python=spec['python'],runtime=spec['runtime'],binding=binding,key=spec['key'],due=due,read=allowed,mode=spec['mode'],child=spec['child']))
  loaded=False;child=False;seq=0
  while True:
   msg=get();arrival=clock()
   if msg.get('op')=='STOP':
    g.fire('worker poison');j.emit('poison',detail=msg);raise PermissionError('worker')
   op=request(msg);seq+=1
   demand(msg['seq']==seq and msg['previous']==previous and last_send<=msg['received_ns']<=msg['checked']<=clock()<due,'wire order')
   demand((msg['pid'],msg['tid'])==(proc.pid,who['tid']),'worker identity')
   ref=sha(enc(msg))
   store(folder/('msg_%03d.json'%seq),enc(msg))
   j.emit('worker_seen',arrival=arrival,request_sha=ref,wire_seq=seq,request_op=op,
          previous_reply=previous,worker_received=msg['received_ns'],worker_checked=msg['checked'],
          child_index=msg.get('binding',{}).get('i'))
   if op=='loaded':
    demand(not loaded and msg['files']==allowed,'module set')
    j.emit('loaded',files=allowed);loaded=True;value=True
   elif op=='child':
    demand(loaded and not child and spec['child']!='none' and msg['argv']==argv,'child order')
    g.child(msg['child'],msg['parent']);observe('child',msg['child']);child=True
    if spec['child']=='abort':raise InterruptedError('tree challenge')
    value=True
   else:
    demand(loaded and child==(spec['child']!='none'),'setup')
    if op=='raw':value=k.save(msg['name'],msg['data'])
    elif op=='end':
     demand(msg['count']==31,'end count')
     k.complete();value=True
    else:
     demand(op in ('reserve','start','entered','return','ack','received'),'operation')
     value=k.transition(op,msg['binding'],msg.get('ticket'),msg.get('data'))
   response(op,value)
   previous,last_send=reply(dict(seq=seq,op=op,due=due,request_sha=ref,value=value))
   if op=='end':break
  end=get()
  demand(set(end)==set('op pid tid seq previous received verified'.split()) and end['op']=='terminal' and
         (end['pid'],end['tid'],end['seq'],end['previous'])==(proc.pid,who['tid'],seq,previous)
         and last_send<=end['received']<=end['verified']<=clock()<due,'terminal')
  j.emit('terminal',proof=end)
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
  if ev and (len(g.exits)!=1+int(spec['child']!='none') or any(x['exit']!=0 for x in g.exits)):
   errors.append(('abnormal members',clock()))
  if k and not k.dead and (errors or not ev or ev['stopped'] or not ev['exit_proved']):
   try:k.fail(RuntimeError('failed shutdown'))
   except BaseException as exc:record('protocol seal',exc)
  try:
   demand(ev and ev['exit_proved'] and not g.errors,'exit proof')
  except BaseException as exc:record('unproved',exc)
  bundle=dict(errors=errors,root_state=k.stage if k else 'NO_KERNEL',evidence=ev,termination=g.receipts,exits=g.exits,census=g.evidence,
    guard_errors=g.errors,ledger_failed=j.bad,faults=k.faults if k else [],memory_advisory={i:{a:x for a,x in n.items() if a!='ticket'} for i,n in k.nodes.items()} if k else {},
    journal_head=j.head,unconfirmed='UNKNOWN')
  try:
   store(folder/'exit.json',enc(bundle))
   j.emit('tree_close',output_sha=sha(enc(bundle)),confirmed=bool(ev and ev['exit_proved']))
  except BaseException as exc:record('log',exc)
  if not ev or not ev['exit_proved'] or errors or j.bad or (k and k.dead) or g.stop.is_set() or clock()>=D:
   try:store(Path(spec['emergency'])/(sha(enc(ident))+'.json'),enc(bundle))
   except BaseException as exc:
    record('emergency',exc)
    try:os.write(2,repr(errors).encode('utf8','replace'))
    except BaseException:pass
   raise RuntimeError('CLOSED_FAILED',errors,g.errors)
 try:
  demand(k and k.stage=='CALLS_SEALED','completion')
  after=j.emit('inner_sealed',used=dict(k.used))
  demand(after<D,'late write')
  store(folder/'after_flush.json',enc(dict(after_ns=after,head=j.head,deadline=D)))
  demand(clock()<D,'tail')
  return j.head
 except BaseException as exc:
  record('seal failed',exc)
  try:store(Path(spec['emergency'])/(sha(enc(ident))+'.tail.json'),enc(bundle))
  except BaseException as ex:record('emergency',ex)
  raise
