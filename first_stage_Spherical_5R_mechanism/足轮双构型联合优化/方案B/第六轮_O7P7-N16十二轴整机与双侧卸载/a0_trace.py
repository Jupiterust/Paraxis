
import sys,os,json,hashlib,re
import numpy as np
from pathlib import Path
from scipy import optimize
root=Path(sys.argv[1]); out=Path(sys.argv[2])
open_set=set(); imports=set()
def audit(ev,args):
 if ev=="open" and isinstance(args[0],(str,bytes)):
  p=os.fsdecode(args[0])
  if len(args)>1 and isinstance(args[1],str) and any(ch in args[1] for ch in 'wax+'):return
  if p.lower().startswith("e:\\paraxis") and os.path.isfile(p):open_set.add(str(Path(p).resolve()))
sys.addaudithook(audit)
def blocked(*a,**kw):raise RuntimeError('A0 no calls are authorized during trace')
for k in ("minimize","linprog","root","least_squares","root_scalar","fsolve","milp"):
 setattr(optimize,k,blocked)
sys.path.insert(0,str(root/"第六轮_O7P7水平足板_第二阶段配载诊断"))
sys.path.insert(0,str(root/"第六轮_O7P7双电机并联差动主动足踝候选"))
import hp_load as h, differential as df
sys.path.insert(0,str(root/'第六轮_O7P7高置同轴跨轮双杆结构对照'))
import cross_geometry
cfg,bd=h.u.setup()
app=json.loads((out/'A0_签批附录34项指纹.json').read_text(encoding='utf8'))['appendix']
files={int(x['id']):Path(x['path']) for x in app}
arc=h.read(files[14])
pose=arc['proof']['rows'][0]
print('anchor', {k:pose.get(k) for k in ['index','node','path_id','side','pose','lift_m','zero']})
spec=h.jm.e.spec()
st=h.u.state(cfg,bd,'L',pose['pose'],0.)
st2,hw=h.augmented(st,spec)
wm,case=h.wheel_state(cfg,bd,h.read(files[15]))
for side in 'LR':
 for k in (0,1,16,32,48,63,64,65,66,68,72,76,80):
  row=arc['proof']['rows'][k]
  pose=np.array(row['pose'])*(np.array([1,-1,-1,1,-1,1]) if side=='R' else 1)
  st_t=h.u.state(cfg,bd,side,pose,row['lift_m'])
  assert st_t is not None
  st_t,_=h.augmented(st_t,spec)
  assert h.u.geom(st_t,side,row['lift_m']) is None,(side,k,h.u.geom(st_t,side,row['lift_m']))
print("state",list(st),list(st['st']),list(st['st']['gg']),list(st["mass_definition"]))
print("wheel matches",case["frame_id"])


stat={str(Path(v.__file__).resolve()) for _,v in sys.modules.items() if getattr(v,'__file__','') and str(v.__file__).lower().startswith('e:\\paraxis')}
for p in stat:
 open_set.add(p)
(out/'A0_实际依赖跟踪_原始路径.json').write_text(json.dumps(sorted(open_set),ensure_ascii=False,indent=2)+'\n',encoding='utf8')



