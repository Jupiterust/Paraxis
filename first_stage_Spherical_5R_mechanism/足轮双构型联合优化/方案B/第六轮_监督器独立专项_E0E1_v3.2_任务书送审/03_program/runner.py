"""Authorized Windows entry only. No implicit grant or retry."""
import time
START=time.perf_counter_ns()
import os,sys,hashlib,json,types,subprocess,traceback,threading
from pathlib import Path
ROOT=Path(__file__).resolve().parent
DOC=ROOT.parent
def bootstrap(pin):
 if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode and sys.flags.utf8_mode):
  raise RuntimeError('interpreter')
 manifest=(DOC/'04_program.json').read_bytes()
 if hashlib.sha256(manifest).hexdigest()!=pin:raise PermissionError('program pin')
 files=json.loads(manifest)
 if set(files)!={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()}:raise PermissionError('files')
 blobs={}
 for name,h in files.items():
  f=(ROOT/name).resolve()
  if not f.is_relative_to(ROOT):raise PermissionError('source path')
  blobs[name]=f.read_bytes()
  if hashlib.sha256(blobs[name]).hexdigest()!=h:raise PermissionError(name)
 for name in ['protocol','jobguard','winwatch','authority','evidence','supervisor']:
  if name in sys.modules:raise RuntimeError('cached project module')
  m=types.ModuleType(name);m.__file__=str(ROOT/(name+'.py'));sys.modules[name]=m
  exec(compile(blobs[name+'.py'],m.__file__,'exec',dont_inherit=True),m.__dict__)
def boss(slot,pin):
 import authority as a,supervisor as s
 from protocol import demand,clock
 root,backup=a.paths()
 demand(slot in ('P01','P02'),'scope')
 try:
  r=a.both(slot+'.root');spec=r['spec']
  demand(spec['slot']==slot and spec['run']==pin and r['pid']==os.getppid() and Path.cwd()==root/slot,'identity')
  e=a.environment(False)
  demand(e['domain']==a.both('E0.json')['domain'],'domain')
  head=s.serve(spec,a.approve,a.claim)
  a.pair(slot+'.boss',dict(head=head,pid=os.getpid(),loaded=a.loaded(),ns=clock()))
 except BaseException:
  a.pair(slot+'.exception',dict(trace=traceback.format_exc(),ns=clock()))
  raise
class Ceiling:
 def __init__(self):
  self.lock=threading.Lock();self.recheck=threading.Event()
  self.done=False;self.label='E0';self.until=START+120_000_000_000
  self.thread=threading.Thread(target=self.loop,daemon=True);self.thread.start()
 def change(self,label,deadline):
  with self.lock:
   if time.perf_counter_ns()>=min(self.until,deadline):raise TimeoutError(self.label)
   self.until=deadline;self.label=label;self.recheck.set()
 def stop(self):
  with self.lock:self.done=True;self.recheck.set()
  self.thread.join()
 def loop(self):
  while True:
   with self.lock:
    if self.done:return
    delta=self.until-time.perf_counter_ns()
    if delta<=0:
     # Last resort. Job handles die with observer. No exit proof on this path.
     os._exit(124)
    self.recheck.clear()
   self.recheck.wait(delta/1e9)
def active(pin,prog,ceiling):
 import authority as a,winwatch,evidence
 from protocol import enc,demand,sha,clock,store
 total=START+2450*a.N;batch=START+240*a.N;e0=START+120*a.N
 root,backup=a.paths()
 demand(Path.cwd()==ROOT,'cwd')
 grant=a.grant(pin)
 demand(grant['programs']==prog,'pin')
 # First exclusive directory survives a crash even before the authority journal.
 demand(not root.exists() and not backup.exists(),'prior attempt')
 root.mkdir();backup.mkdir()
 stage='E0';events=[]
 try:
  a.pair('authority.json',dict(pin=pin,grant=grant,origin=START,written=clock(),argv=sys.orig_argv,
        deadline=dict(total=total,batch=batch,stage=e0)))
  a.verify_sources()
  env=a.read(DOC/'08_environment.json')
  # Launcher supplies the two-key allowlist. No credential copying.
  report=a.environment(True)
  for path in (root,backup):
   demand(not path.is_junction() and not path.is_symlink() and path.resolve()==path,'storage')
  a.pair('E0.seal',dict(report=report,seal=clock(),deadline=e0,entry=os.getpid(),status='admitted'))
  e1=clock()
  demand(e1<e0 and a.both('E0.seal')['report']==report and clock()<e0,'E0')
  a.pair('E0.json',dict(pin=pin,origin=START,domain=report['domain'],E1start=e1,seal_sha=a.digest(root/'E0.seal')))
  demand(clock()<e0,'E0 tail')
  phase=e1+120*a.N;end=min(total,batch,phase)
  stage='E1';unit_ns=0;ceiling.change('E1 outer',min(end,e1+44*a.N))
  for slot in ['P01','P02']:
   stage=slot;events=[];anchor=clock()
   ceiling.change(slot,min(end,anchor+a.POLICY['units'][slot][-1]*a.N))
   demand(anchor-e1-unit_ns<44*a.N,'periphery')
   spec=a.make_spec(slot,anchor,pin);D=a.deadline(spec)
   demand(D-anchor==spec['unit_cap_ns'] and a.approve(spec),'no room or admission')
   ceiling.change(slot,D)
   a.pair(slot+'.root',dict(spec=spec,spec_sha=sha(enc(spec)),pid=os.getpid(),D=D,at=clock()))
   f=root/slot;f.mkdir()
   exe=[sys.executable,'-I','-S','-B','-X','utf8']
   cmd=exe+[str(ROOT/'runner.py'),'boss',pin,prog,slot]
   worker=exe+[str(ROOT/'worker.py')]
   obs=winwatch.watch(f,cmd,spec['argv'] if slot=='P02' else [],worker,D,spec['guard'],events)
   demand(clock()<D-spec['guard'],'late exit')
   store(f/'outside.json',enc(obs))
   a.pair(slot+'.outer',obs)
   verdict=evidence.unit(root,DOC,slot)
   b=a.both(slot+'.boss')
   demand(b['head']==verdict['tail'] and b['pid']==obs['members']['boss']['pid'] and b['ns']<D,'boss seal')
   a.pair(slot+'.audit',verdict)
   a.pair(slot+'.close',dict(verdict='PASS',finished=clock(),pin=pin,D=D,audit=a.digest(root/(slot+'.audit'))))
   finished=clock()
   demand(finished<D and a.both(slot+'.close')['D']==D and clock()<D,'unit close')
   unit_ns+=finished-anchor
   ceiling.change('E1 outer',min(end,e1+unit_ns+44*a.N))
   a.pair(slot+'.clock',dict(anchor=anchor,flushed=finished,deadline=D,unit_ns=finished-anchor))
  stage='final'
  demand(a.verify_sources() and a.grant(pin)==grant,'final identity')
  result=evidence.batch(root,backup,DOC,pin)
  a.pair('review.json',result)
  a.pair('batch.seal',dict(result=a.digest(root/'review.json'),domain=report['domain'],units_ns=unit_ns,
           start=START,stage=e1,deadline=end,sampled=clock(),decision='await independent review'))
  t=clock()
  demand(t<min(end,e1+unit_ns+44*a.N),'delivery limit')
  a.pair('tail.json',dict(confirmed=t,remaining_ns=min(end,e1+unit_ns+44*a.N)-t,head=a.digest(root/'batch.seal')))
  final=clock()
  demand(final<min(end,e1+unit_ns+44*a.N),'tail late')
  print(json.dumps(dict(origin=START,after_flush=final,tail=a.digest(root/'tail.json'),deadline=min(end,e1+unit_ns+44*a.N))),flush=True)
  demand(clock()<min(end,e1+unit_ns+44*a.N),'final output')
 except BaseException:
  trace=traceback.format_exc()
  for folder in (backup,root):
   try:store(folder/'failed.json',enc(dict(stage=stage,observed=clock(),start=START,trace=trace,events=events,dispatch=False)))
   except BaseException:pass
  raise
if __name__=='__main__':
 mode,pin,prog,*extra=sys.argv[1:]
 if (mode, len(extra)) not in [('outer',1),('boss',1)]:raise PermissionError('no such entry')
 if mode=='boss':
  bootstrap(prog);boss(extra[0],pin)
 else:
  import ctypes as c
  tick=c.c_int64()
  if not c.windll.kernel32.QueryPerformanceCounter(c.byref(tick)) or not 0<int(extra[0])<=tick.value:
   raise RuntimeError('shell clock')
  START-=(tick.value-int(extra[0]))*100
  ceiling=Ceiling()
  try:
   bootstrap(prog);active(pin,prog,ceiling)
  finally:ceiling.stop()
