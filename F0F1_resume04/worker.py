import sys,os,json,hashlib,subprocess,time,traceback,importlib
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here/'lib')]
sys.path.append(str(Path(sys.executable).parent/'Lib'/'site-packages'))
cfg=json.loads(sys.stdin.readline())
mode=cfg['mode']
assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode
def hook(event,args):
 if event=='open':
  p=args[0]
  if not isinstance(p,(str,bytes)):return
  s=os.path.abspath(os.fsdecode(p)).replace('/','\\').lower()
  if s.startswith(str(here/'lib').lower()+'\\') and not (args[2] & (os.O_WRONLY|os.O_RDWR|os.O_TRUNC|os.O_CREAT)):return
  if s.startswith('e:\\paraxis\\') and not s.startswith(str(here).lower()+'\\'):
   if mode!='G0' or args[2] & (os.O_WRONLY|os.O_RDWR|os.O_TRUNC|os.O_CREAT):raise PermissionError('input boundary')
  if cfg['dry'] and ('paraxis' in s and not s.startswith(str(here).lower()+'\\')):
   raise PermissionError('dry:no case')
  if '\\paraxis\\' in s and not s.startswith(str(here).lower()+'\\') and s.endswith(('.py','.pyd','.pyc','.pkl','.binx')): 
   if cfg['dry'] or args[2] & (os.O_WRONLY|os.O_RDWR|os.O_TRUNC|os.O_CREAT):raise PermissionError('unapproved project file')
 if event=='pickle.find_class':raise PermissionError('no pickle')
 if event=='subprocess.Popen' and mode not in ('tree','short'):raise PermissionError('subprocess')
sys.addaudithook(hook)
import ports as p
p.startup(cfg)
def main():
 if mode in ('tree','short'):
  t=subprocess.Popen([sys.executable,'-I','-S','-B','-c','import time;time.sleep(160)'],creationflags=8,close_fds=True,stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  p.ask('grandchild',pid=t.pid)
  time.sleep(160)
  return
 import geometry_ops as go,proof,legacy_terms as lt,admission,static_fields
 import numpy as np
 from flint import arb,ctx
 assert ctx.prec==192
 mods={n:str(m.__file__) for n,m in sys.modules.items() if getattr(m,'__file__',None)}
 assert 'highspy' not in mods
 # no new project/solver imports after allowed initialization
 class Fence:
  def find_spec(self,fullname,path=None,target=None):
   if fullname.split('.')[0] in ('highspy','pickle5','old','poses','legacy','active_geometry','r62_detailed','differential','phase3','synthetic_old','paraxis_stage_b_ankle') or fullname.startswith(('scipy.optimize','scipy.sparse.linalg._dsolve')):raise PermissionError(fullname)
   if path is None and fullname not in sys.stdlib_module_names and fullname not in ('numpy','flint','scipy'):raise PermissionError(fullname)
   return None
 sys.meta_path.insert(0,Fence())
 p.save('imports',mods)
 # Only the frozen geometry routines may call linear algebra. No optimizers or solvers.
 def banned(*a,**kw): raise PermissionError('excluded entry')
 for mod in tuple(sys.modules.values()):
  if (getattr(mod,'__name__','') or '').startswith('scipy.optimize'):
   for name in ('root','root_scalar','fsolve','newton','least_squares','linprog','milp','minimize'):
    if hasattr(mod,name):setattr(mod,name,banned)
 if mode=='test':
  for check in ('old','highspy','synthetic_old','phase3','poses'):
   try:importlib.import_module(check)
   except PermissionError:continue
   raise RuntimeError('import fence')
  try: open('E:/Paraxis/not_an_input')
  except PermissionError:pass
  else: raise RuntimeError('dry read')
  for step in ('reserve','return'):
   for fault in ('write','readback','lost','truncated','collision'):
    assert p.ask('fault',fault=fault,step=step)=='rejected'
  for kind in ['LP','difference','Newton','CAD','static','interval','proxy_dense','hidden','poses']:
   assert not p.ask('reserve',kind=kind,tag='0',ix=0,physical=p.key,slot=p.slot,outer=p.slot,h='0'*64)
  for field in ('outer','slot','physical','tag','ix'):
   sample=dict(kind='lower_closed',tag='0',ix=0,physical=p.key,slot=p.slot,outer=p.slot,h='1'*64)
   sample[field]='wrong'
   assert not p.ask('reserve',**sample)
  assert not p.ask('reserve',kind='n16_inverse',tag='wrong-side',ix=0,physical=p.key,slot=p.slot,outer=p.slot,h='0'*64)
  before=len(p.bodies)
  for fn in (go.lower_closed,go.planar_inverse,go.analytic_state,lt.distance_components_from_points,lt.inverse,lt.geometry,proof.assemble,proof.bound):
   import inspect
   try:fn.__wrapped__(**{x:None for x in inspect.signature(fn).parameters})
   except p.Denied:pass
   else:raise AssertionError('raw entry')
  assert before==len(p.bodies)
  p.save('raw_denials',dict(body_count=before,blocked=8))
  for fn in [lt.inverse,go.planar_inverse,lt.geometry,proof.bound]:
   try:fn(_slot='R')
   except p.Denied:pass
   else:raise AssertionError('unpermitted native')
  assert before==len(p.bodies)
  alias=go.lower_closed
  for j in range(8):alias(_slot=j)
  go.analytic_state(_slot='LR')
  for fn in [lt.inverse,lt.geometry]:
   for s in 'LR':fn(_slot=s)
  proof.assemble(_slot='LR');proof.bound(_slot='LR')
  assert not p.ask('start',ticket=p.slot+'.01',h='3'*64)
  for fn in (alias,lt.inverse,lt.geometry,proof.assemble,proof.bound):
   try:fn(_slot='8')
   except p.Denied:pass
   else:raise AssertionError('replay')
  assert len(p.bodies)==31
  p.save('raw_dry',dict(normal=['left','right'],passed=False))
  try:raise ArithmeticError('synthetic')
  except ArithmeticError:assert p.ask('dryraw')=='locked'
  # Synthetic scalar library sanity only
  assert (arb(1)/3*3).contains(1)
  assert arb.atan2(arb(1),arb(1)).contains(arb.pi().mid()/4) or abs(arb.atan2(arb(1),arb(1))-arb.pi()/4)<arb('1e-35')
  p.save('test_pass',dict(native=p.bodies,passed=True,precision=ctx.prec))
 elif mode=='G0':admission.enter(cfg)
 else:
  assert mode=='G1'
  payload=Path(cfg['input']).read_bytes()
  assert hashlib.sha256(payload).hexdigest()==cfg['payload']
  go.run(json.loads(payload),cfg['index'])
 p.save('imports_final',{n:str(m.__file__) for n,m in sys.modules.items() if getattr(m,'__file__',None)})
 assert p.ask('end',count=p.index)
try:main()
except BaseException:
 p.ask('failure',error=traceback.format_exc())
 sys.exit(2)
