from pathlib import Path
import json,csv,math,numpy as np
d=Path(__file__).parent;c=d/'CAD_223704'
g=json.loads((d/'geometry.json').read_bytes())
rows=list(csv.DictReader((c/'mesh_review.csv').open(encoding='utf-8-sig')))
flag=[r for r in rows if float(r['screen_mm'])<=0]
for r in flag:
 a,b=r['A'],r['B']; grp=g[r['case']]
 if b=='roll':
  label='Roll pin mounted in foot post, nominal equal diameter';limit=0.
 elif b.startswith('rollb'):
  label='axial gap: inner post vs flange';limit=11-10.9
 elif b.endswith('_washer'):
  label='axial gap: stationary near support vs concentric washer';limit=9-8.95
 else:
  assert (a,b)==('N1_V_fork','N1_V_Seat')
  label='V-centered relative motion, same eye translation cancels'
  z=grp['channels'][0]
  def v(n):return np.array(json.loads((c/(n+'.mesh.json')).read_bytes())).reshape(-1,3)
  A=v('R_E_base');B=v('D_Seat')
  th=grp['dp']+grp['dr']
  x=np.array(z['n']);p=grp['p'];q=grp['r']
  y=np.array([math.sin(p)*math.sin(q),math.cos(q),-math.cos(p)*math.sin(q)])
  def proj(y):return y-y.dot(x)*x
  N=np.linalg.norm
  e=2*math.sin(z['dn']/2);u=proj(np.array([0.,1,0]));w=proj(y)
  f=e/(N(u)-e)+(e+th)/(N(w)-e-th)
  h=f/(N(u/N(u)+w/N(w))-f)
  da=N(A,axis=1).max()*th
  db=(abs(B)@[e,h+e,h]).max()
  limit=float(r['mesh_mm'])-da-db-1e-5
  print('V',da,db,limit)
 r.update(method=label,adjusted_nominal_mm=limit)
assert len(flag)==57
with (d/'review57.csv').open('w',encoding='utf-8-sig',newline='') as f:
 out=csv.DictWriter(f,flag[0]);out.writeheader();out.writerows(flag)
print('next V', min(float(q['screen_mm']) for q in rows if float(q['screen_mm'])>0))
