"""Empty only. Dedicated trusted interpreter; no OS isolation claim."""
import sys,os,threading,time,hashlib,json,subprocess,inspect,types,math,struct,collections
from pathlib import Path
ROOT=Path(__file__).resolve().parent
CHILD=[sys.executable,'-I','-S','-B','-c',
 'import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();sys.exit(0) if sys.stdin.buffer.read(1)==b"Q" else time.sleep(240)']
def isolated(cfg,wire,received):

 if set(cfg)!={'mode','key','read','child','binding','due','argv','python','runtime','capture'}:raise ValueError('schema')
 if cfg['mode']!='EMPTY' or not cfg['key'].startswith('EMPTY/'):raise PermissionError('sealed')
 if not (sys.flags.no_site and sys.flags.isolated and sys.dont_write_bytecode and __debug__):raise PermissionError('isolation')
 if cfg['argv']!=CHILD or sys.version!=cfg['runtime'] or hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest()!=cfg['python']:raise PermissionError('image')
 def timely():
  if time.perf_counter_ns()>=cfg['due']:raise TimeoutError('expired')
 timely()
 names=['protocol.py','ports.py','payload.py','empty/geometry_ops.py','empty/legacy_terms.py','empty/proof.py']
 if set(names)!=set(cfg['read']):raise PermissionError('allowlist')
 paths={n:(ROOT/n).resolve() for n in names}
 if any(not p.is_relative_to(ROOT) for p in paths.values()):raise PermissionError('path')
 blobs={n:p.read_bytes() for n,p in paths.items()}
 if {n:hashlib.sha256(v).hexdigest() for n,v in blobs.items()}!=cfg['read']:raise PermissionError('hash')
 if any(p.stem in sys.modules for p in paths.values()):raise PermissionError('cache')
 units=[compile(blobs[n],str(p),'exec',dont_inherit=True) for n,p in paths.items()]
 cfg['cfg_received']=received;cfg['cfg_hash']=hashlib.sha256(wire).hexdigest()
 capture=Path(cfg['capture']).open('xb',buffering=0)
 def log(tag,**data):
  row=dict(event=tag,pid=os.getpid(),tid=threading.get_native_id(),ns=time.perf_counter_ns(),**data)
  raw=json.dumps(row,sort_keys=True,separators=(',',':')).encode()+b'\n'
  if capture.write(raw)!=len(raw):raise IOError('trace')
  os.fsync(capture.fileno())
 paths_loaded=sorted({str(Path(m.__file__).resolve()) for m in tuple(sys.modules.values()) if getattr(m,'__file__',None) and not m.__file__.startswith('<')})
 st=os.fstat(2)
 log('config',stderr_id=[st.st_dev,st.st_ino],modules=paths_loaded,key=cfg['key'],received=received,digest=cfg['cfg_hash'],files=cfg['read'])
 def profile(frame,event,arg):
  if event!='call':return
  name=frame.f_code.co_name
  where=frame.f_globals.get('__name__')
  if where=='payload' and name=='synthetic':
   marker=frame.f_locals['marker'];s=sys.modules['ports'].session
   if s.consumed is None or s.consumed[0]!=marker[0]:raise RuntimeError('unmatched')
   log('body',i=marker[0],entry=marker[2],sha=marker[4]['input_sha'],consume=s.consumed[1],
       permit=hashlib.sha256(marker[3].encode()).hexdigest(),frame=frame.f_back.f_code.co_name)
   s.consumed=None
  elif where=='ports' and name=='gate':
   prev=frame.f_back
   if prev.f_code.co_name=='launch' and prev.f_locals.get('i')==0 and 'alias' in prev.f_locals:
    alias=prev.f_locals['alias'];reg=sys.modules['ports'].registry['geometry_ops.lower_closed']
    log('alias',i=0,entry='geometry_ops.lower_closed',lineno=prev.f_lineno,
        source=cfg['read']['payload.py'],same=alias is reg and alias is sys.modules['geometry_ops'].lower_closed,
        gate_id=id(reg),alias_id=id(alias))
 sys.setprofile(profile)
 sys.path[:]=[]
 state={'armed':False,'spawned':False,'dead':False}
 def deny(event):
  state['dead']=True
  if 'ports' in sys.modules and hasattr(sys.modules['ports'],'poison'):
   sys.modules['ports'].poison(PermissionError(event))
  raise PermissionError(event)
 def hook(event,args):
  if event=='exec':
   if not units or args[0] is not units[0]:deny(event)
   units.pop(0)
  if event=='open' and type(args[0]) is not int:deny(event)
  if event in ('compile','import','pickle.find_class','marshal.loads','ctypes.dlopen','os.system','os.startfile','os.spawn','sys.settrace','sys.setprofile'):deny(event)
  if event=='subprocess.Popen':
   if not state['armed'] or state['spawned'] or tuple(args)!=(sys.executable,subprocess.list2cmdline(CHILD),None,None):deny(event)
   state['armed']=False;state['spawned']=True;timely()
 child_stream=None
 if cfg['child']=='normal':
  child_err=(Path(cfg['capture']).parent/'child.stderr.bin').open('xb',buffering=0)
 elif cfg['child']!='none':raise ValueError('child mode')
 sys.addaudithook(hook)
 for n,p in paths.items():
  timely()
  m=types.ModuleType(p.stem);m.__file__=str(p);sys.modules[p.stem]=m
  exec(units[0],m.__dict__)
  if p.stem=='ports':
   m.session=m.Session(cfg,m.dispatch);m.session.bound=False
 import ports,protocol,payload
 s=ports.session
 protocol.demand(not state['dead'] and len(ports.registry)==8 and not units,'registry')
 s.callsites={name:{(payload.synthetic if name.endswith(('.planar_inverse','.distance_components_from_points')) else payload.launch).__code__} for name in ports.registry}
 s.bound=True
 b=cfg['binding']
 protocol.demand(s.owner==(b['pid'],b['tid']),'thread identity')
 protocol.demand(ports.ask('loaded',files=cfg['read']),'loaded')
 if cfg['child']!='none':
  timely();state['armed']=True
  with child_err,subprocess.Popen(CHILD,executable=sys.executable,creationflags=8,close_fds=True,
       stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=child_err) as p:
   protocol.demand(state['spawned'] and p.stdout.read(5)==b'READY','child ready')
   protocol.demand(ports.ask('child',child=p.pid,argv=CHILD,parent=os.getpid()),'child registration')
   a,e=p.communicate(b'Q',timeout=4)
   os.fsync(child_err.fileno());st=os.fstat(child_err.fileno())
   protocol.demand(p.returncode==0 and not a and e is None and st.st_size==0,'child exit')
  child_stream=dict(file_id=[st.st_dev,st.st_ino],pid=p.pid,closed=child_err.closed,length=st.st_size)
 payload.launch(cfg['mode'],None)
 protocol.demand(not state['dead'] and state['spawned']==(cfg['child']!='none'),'child count')
 protocol.demand(ports.ask('end',count=s.i),'seal')
 s.check()
 terminal=dict(op='terminal',pid=b['pid'],tid=b['tid'],seq=s.seq,previous=s.previous,received=s.received,verified=protocol.clock())
 log('terminal',receipt=terminal,child_stream=child_stream);capture.close()
 protocol.demand(sys.getprofile() is profile,'profile missing')
 s.check();sys.stdout.buffer.write(protocol.enc(terminal)+b'\n');sys.stdout.buffer.flush()
if __name__=='__main__':
 sys.stdout.write(json.dumps(dict(pid=os.getpid(),tid=threading.get_native_id()))+'\n');sys.stdout.flush()
 wire=sys.stdin.buffer.readline();received=time.perf_counter_ns()
 isolated(json.loads(wire),wire,received)
