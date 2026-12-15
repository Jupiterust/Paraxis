"""Read archived AP203 text by topology. No CAD kernel."""
import re,csv,sys
from pathlib import Path
e=Path(sys.argv[1]);root=e/'M4F3_20261215/S/CAD_110239'
data=[]
targets={'E_crank':{2,4.75,6.012,9},'E_case':{10.8,6.95,9.3,1.51},'E_shaft':{6.8,6,4.5,2.85,2.5},'E_support':{7.4,4.53,1.5},'E_washer':{6.6,4.56},'E_retain':{6.1,2.5},'E_bridge_cross':{3,2.2},'E_bolt':{1.5,2.7}}
for filename in ['M4F3S_F0_L.STEP','M4F3S_S1_R.STEP']:
 entities=dict(re.findall(r'#(\d+)\s*=\s*([^;]+);',(root/filename).read_text('latin1')))
 for id0,expr in entities.items():
  if not expr.startswith('MANIFOLD_SOLID_BREP'):continue
  name=expr.split("'")[1]
  if name not in targets:continue
  q=[id0];visited=set();radii=set();xyz=[set(),set(),set()]
  while q:
   i=q.pop()
   if i in visited:continue
   visited.add(i);s=entities[i]
   if s.startswith('CYLINDRICAL_SURFACE'):radii.add(round(float(s.split(',')[-1].split(')')[0]),7))
   if s.startswith('VERTEX_POINT'):
    point=entities[re.findall(r'#(\d+)',s)[0]]
    for axis,val in zip(xyz,point.split('(')[-1].split(')')[0].split(',')):axis.add(round(float(val),7))
   q.extend(re.findall(r'#(\d+)',s))
  assert not targets[name]-radii,(name,radii)
  if name=='E_case':assert {0,5.78,9.2,16,25,31,43,49}<=xyz[2]
  if name=='E_shaft':assert {-10,-6.6,6.86,22.5,33.1}<=xyz[2] and {-4.55,4.55}<=xyz[1]
  if name=='E_crank':assert {-4.559,4.559}<=xyz[1] and 12.4 in xyz[0]
  data.append([filename,id0,name,'计算得到',sorted(radii),*[sorted(v) for v in xyz]])
assert len(data)==16
with Path(sys.argv[2]).open('x',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['file','entity','body','status','cylinder_radii_mm','vertex_X_mm','vertex_Y_mm','vertex_Z_mm']);w.writerows(data)
print('PASS',len(data),'STEP solid records')

