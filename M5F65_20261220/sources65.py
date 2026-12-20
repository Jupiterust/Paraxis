from setup65 import *
import hashlib,json
src={};pri={}
def add(x,h=''):
 q=Path(x)
 if not q.is_absolute():q=root/q
 q=q.resolve()
 if '__pycache__'in q.parts or not q.is_relative_to(root):return
 assert q.is_file(),q
 src[q]=1
 if h:
  assert pri.setdefault(q,h.upper())==h.upper()
for d in ('baseline','center','touch'):
 for r in rows(base/d/'inputs.csv'):add(r['path'],r['sha256'])
for d in ['joint','align','center']:
 for f in Path(d).glob('reads*.json'):
  for q in json.loads(f.read_bytes()):
   if Path(q).is_file():add(q)
ids={r[k]for r in rows('joint/plan.csv')for k in ('lo','hi')}
for group in ['contact','mid']:
 for r in rows(f61/group/'map.csv'):
  if r['uid']in ids:add(f61/group/'static'/(r['tick']+'.npz'))
for r in rows(root/'M5F35_20261219/guarded/raw28.csv'):
 if r['uid']in ids:add(r['ref'])
for d,files in [(prev,'REPORT.md gate.py F64.html test.js inputs.csv physics.py joint/run.py solve.ps1 prepare_release.py sources64.py view64.py drive/safe_loads.npz drive/safe_dynamic.csv drive/safe_timing.csv drive/safe_knots.csv'),(root,'M5F63_20261220/dyn/run63.py M5F35_20261219/guarded/grid.npz M5F35_20261219/guarded/raw28.csv M5F35_20261219/rail/frame.npz M5F60_20261220/exit/core60.py'),(f61,'contact/map.csv mid/map.csv mid/reload.py mid/area.npy mid/slow.py'),(root/'M5F60_20261220','land/landmodel.py smooth/env.ps1 smooth/transit60.py'),(root,'M5F39_20261219/tensor.npz M5F38_20261219/mass/coeff.npz')]:
 for name in files.split():add(d/name)
for q in root.glob('M5F*_*/*env.ps1'):
 if q.parent.name.split('_')[0][4:].isdigit() and int(q.parent.name.split('_')[0][4:])<=59:add(q)
add(f61/'mid/slow.py')
for d in {root/q.relative_to(root).parts[0]for q in src}:
 if (d/'SHA256.txt').exists():
  for line in (d/'SHA256.txt').read_text('utf-8-sig').splitlines():
   h,_,path=line.partition('  ')
   if d/path in src:add(d/path,h)
out=[]
for q in sorted(src):
 h=hashlib.sha256(q.read_bytes()).hexdigest().upper()
 assert h==pri.get(q,h),q
 out.append(dict(relative=q.relative_to(root).as_posix(),original=q,bytes=q.stat().st_size,sha256=h,prior_or_agent=int(q in pri)))
print(len(out),len(pri),sum(r['bytes']for r in out))
save('inputs.csv',out)



