"""Isolated worker. No switch capable of granting a real run in this revision."""
import sys,os,threading,time,hashlib,json,subprocess,inspect,types,math,struct
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def isolated(cfg):
 mode=cfg['mode']
 if mode!='EMPTY' or not cfg['key'].startswith('EMPTY/'):raise PermissionError('case authority absent')
 if not (sys.flags.no_site and sys.flags.isolated and sys.dont_write_bytecode and __debug__):
  raise PermissionError('environment')
 base=ROOT/('empty' if mode=='EMPTY' else 'guarded')
 allow={str((ROOT/n).resolve()).casefold():h for n,h in cfg['read'].items()}
 def hook(event,args):
  if event=='open' and not isinstance(args[0],int):
   name=os.path.normcase(os.path.abspath(os.fsdecode(args[0]))).casefold()
   if name not in allow or args[2]&(os.O_WRONLY|os.O_RDWR|os.O_TRUNC|os.O_CREAT):raise PermissionError(name)
  if event in ('pickle.find_class','marshal.loads','ctypes.dlopen','os.system','os.startfile'):
   raise PermissionError(event)
  if event=='subprocess.Popen':
   if cfg['child'] not in ('normal','abort','timeout') or args[0]!=sys.executable:raise PermissionError(event)
 sys.addaudithook(hook)
 class Fence:
  def find_spec(self,name,path=None,target=None):
   if name not in ('ports','protocol','payload','geometry_ops','legacy_terms','proof'):raise PermissionError(name)
 sys.meta_path.insert(0,Fence());sys.path[:]=[str(base),str(ROOT)]
 for f,h in allow.items():
  if hashlib.sha256(Path(f).read_bytes()).hexdigest()!=h:raise PermissionError(f)
 import ports,protocol,payload
 ports.session=ports.Session(cfg,ports.dispatch)
 b=cfg['binding']
 protocol.demand(os.getpid()==b['pid'] and threading.get_native_id()==b['tid'],'thread identity')
 import geometry_ops,legacy_terms,proof
 provenance={str(Path(m.__file__).resolve()).casefold() for m in
     (ports,protocol,payload,geometry_ops,legacy_terms,proof)}
 protocol.demand(provenance==set(allow),'unexpected modules')
 protocol.demand(ports.ask('loaded',files=allow),'import')
 if cfg['child']!='none':
  p=subprocess.Popen([sys.executable,'-I','-S','-B','-c',
    'import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();sys.exit(0) if sys.stdin.buffer.read(1)==b"Q" else time.sleep(240)'],
    creationflags=8,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
  protocol.demand(p.stdout.read(5)==b'READY' and ports.ask('child',child=p.pid),'child')
  if cfg['child']=='normal':
   a,e=p.communicate(b'Q',timeout=4);protocol.demand(p.returncode==0 and not a and not e,'child exit')
  else:time.sleep(240);raise TimeoutError('watchdog missed')
 payload.launch(mode,None)
 protocol.demand(ports.ask('end',count=ports.session.i),'seal')
if __name__=='__main__':
 sys.stdout.write(json.dumps(dict(pid=os.getpid(),tid=threading.get_native_id()))+'\n');sys.stdout.flush()
 isolated(json.loads(sys.stdin.buffer.readline()))
