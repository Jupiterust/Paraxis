import sys,os,hashlib,threading,time,json,subprocess,importlib
from pathlib import Path
from functools import lru_cache
here=Path(__file__).resolve().parent
info=json.loads(sys.stdin.buffer.readline())
assert sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode and __debug__
assert info['dry'] and info['key'].startswith('EMPTY/')
mode=info['mode']
def path(s):return os.path.normcase(os.path.abspath(s))
files={path(here/name):sha for name,sha in info['allow'].items()}
for name,digest in files.items():assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest
def hook(event,args):
 if event=='open':
  f=args[0]
  if not isinstance(f,int) and (path(os.fsdecode(f)) not in files or args[2]&(os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_TRUNC)):raise PermissionError(str(f))
 if event in ('pickle.find_class','ctypes.dlopen','os.system','os.startfile','marshal.loads'):raise PermissionError(event)
 if event=='subprocess.Popen' and mode not in ('short','tree','abort_tree','normal_tree'):raise PermissionError(event)
sys.addaudithook(hook)
class Fence:
 def find_spec(self,name,path=None,target=None):
  if name not in ('ports','geometry_ops','legacy_terms','proof'):raise PermissionError(name)
sys.meta_path.insert(0,Fence())
sys.path[:]=[str(here),str(here/'entries')]
import ports as p
p.startup(info)
if mode=='nul_denied':
 try:
  fd=os.open(os.devnull,os.O_RDWR)
 except PermissionError as ex:
  assert str(ex)==os.devnull
  assert p.ask('reproduction',device=os.devnull,exception=type(ex).__name__)
  assert p.ask('end',count=0)
  sys.exit(0)
 else:
  os.close(fd)
  raise RuntimeError('device unexpectedly open')
if mode in ('tree','short','abort_tree','normal_tree'):
 child=subprocess.Popen([sys.executable,'-I','-S','-B','-c','import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();cmd=sys.stdin.buffer.read(1);sys.exit(0) if cmd==b"Q" else time.sleep(240)'],creationflags=8,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
 assert child.stdout.read(5)==b'READY'
 assert p.ask('child',child=child.pid,ready=True)
 if mode=='normal_tree':
  out,err=child.communicate(b'Q',timeout=4);assert child.returncode==0 and not out and not err
  assert p.ask('end',count=0)
 else:time.sleep(240)
 sys.exit(0)
import geometry_ops as go,legacy_terms as lt,proof
modules={m.__name__:path(m.__file__) for m in (go,lt,proof,p)}
assert set(modules.values())==set(files)
assert p.ask('imports',modules=modules)
if mode.startswith('fault_'):
 try:go.lower_closed(_slot=0)
 except (EOFError,p.Denied):sys.exit(7)
 raise RuntimeError('failed open')
assert mode=='test'
def refuse(tag,fn):
 before=len(p.bodies)
 try:fn()
 except (PermissionError,p.Denied,AttributeError) as e:
  assert len(p.bodies)==before
  assert p.ask('denied',why=tag,delta=len(p.bodies)-before,exc=type(e).__name__)
 else:raise RuntimeError(tag)
for name in ['old','old.poses','poses','scipy.optimize','highspy','differential','pickle','numpy','paraxis_stage_b_ankle']:
 refuse('import '+name,lambda:importlib.import_module(name))
refuse('case file',lambda:open(here.parent/'NO_CASE_ALLOWED'))
refuse('unwrapped',lambda:getattr(go.lower_closed,'__wrapped__')())
refuse('cache read',lambda:open(here/'cache.npy','rb'))
refuse('subprocess',lambda:sys.audit('subprocess.Popen',None,None,None,None))
for kind in ('LP','Newton','CAD','static','interval','difference','proxy_dense','poses','reload'):
 assert not p.ask('reserve',**p.request(kind,'0',0,p.key,p.slot,p.slot))
for field in ('slot','key','parent','ix','h','tag'):
 q=p.request('lower_closed','0',0,p.key,p.slot,p.slot);q[field]='wrong'
 assert not p.ask('reserve',**q)
for fn in (lt.inverse,go.planar_inverse,lt.geometry,proof.bound):
 refuse('out_of_order '+fn.__name__,lambda:fn(_slot='R'))
refuse('foreign args',lambda:go.lower_closed(0,_slot=0))
alias=go.lower_closed
for i in range(8):alias(_slot=i)
refuse('fifth',lambda:alias(_slot=8))
go.analytic_state(_slot='LR')
refuse('wrong side',lambda:lt.inverse(_slot='R'))
for fn in (lt.inverse,lt.geometry):
 for side in 'LR':fn(_slot=side)
proof.assemble(_slot='LR');proof.bound(_slot='LR')
assert p.bodies==p.plan()
h=p.request('lower_closed','0',0,p.key,p.slot,p.slot)['h']
assert not p.ask('start',ticket=p.slot+'.01',h=h)
for tag,fn in [('alias',alias),('reflect',getattr(go,'lower_closed')),('extra_proxy',lt.geometry),('cache_alias',lru_cache()(lt.inverse)),('extra_bound',proof.bound)]:
 refuse(tag,lambda:fn(_slot='0'))
raw=dict(normal=['left','right'],passed=False)
assert p.ask('save',data=raw,h=p.digest(raw))
def simulated_bound():raise ArithmeticError('injected')
try:simulated_bound()
except ArithmeticError:assert p.ask('readback',h=p.digest(raw))
assert p.ask('end',count=p.index,body=p.bodies)
