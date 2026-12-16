from pathlib import Path
import sys
sys.path.insert(0,'E:/Paraxis/M4K_20261216')
from geom import *
u=list(walk(read(Path('DP05.step')),TopAbs_SOLID))
v=list(walk(read(root/'M4J2R3_20261216/DP04.step'),TopAbs_SOLID))
assert len(u)==len(v)==13
print('weights delta', [round(.0027*(mass(g)-mass(f)),6) for g,f in zip(u,v)])
rows=[]
for i,sign in [(0,-1),(1,1)]:
 for dx in [0,.03,.5,2.,4.99,6.,12.,33.,41.]:
  T=np.eye(4);T[0,3]=sign*dx
  g=tx(u[i],T);f=u[2]
  q=BRepAlgoAPI_Common(g,f)
  assert q.IsDone()
  rows.append(dict(yoke=i,pull=dx,vol=mass(q.Shape()),gap=dist(g,f)))
assert max(abs(t['vol']) for t in rows)<1.e-6
with Path('assembly.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
