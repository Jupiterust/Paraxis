"""Read-only historical slot reconciliation. Use S13 exactly as recorded."""
from pathlib import Path
import csv,hashlib,io,json,math
base=Path(__file__).resolve().parent
root=base.parent
mi=next(root.glob('first_stage*/足轮*/方案B/第六轮_任务书待联合审核/*首批_技术补正*/输入依赖及SHA256清单.csv'))
sources={}
for r in csv.DictReader(io.StringIO(mi.read_text('utf-8-sig'))):
 if r['ID'] in ('S13','path-D-F0','T16','X01','X02'):
  f=root/r['原路径相对E_Paraxis']
  assert hashlib.sha256(f.read_bytes()).hexdigest().upper()==r['冻结实测SHA256']
  sources[r['ID']]=f
a,b=[json.loads(sources[n].read_bytes()) for n in ('S13','path-D-F0')]
g=a['contact'];q=a['result']
assert g['grid']==q['slot_contact_force'] and len(g['grid'])==1440
assert len(q['contact_xyz_m'])==720 and a['side']=='L' and q['group']==['E','']
assert a['x_world_m_rad']==json.loads((root/'F0F1_resume04/run/G0/context.json').read_bytes())['body']
assert b['foot_plate_R']==[[[1,0,0],[0,1,0],[0,0,1]]]*2 and b['footprint_world']==[[0,-.125,.05],[0,.125,.055]]
buf=io.StringIO()
w=csv.writer(buf)
w.writerow('slot0,side,material0,ix,iy,area_mm2,local_x_m,local_y_m,local_z_m,world_x_m,world_y_m,world_z_m,source,fx,fy,fz'.split(','))
for h,f in enumerate(g['grid']):
 i,j=divmod(h,720);x,y=divmod(j,20)
 area=25 if x>=4 or not 6<=y<=13 else (20 if y in (6,13) else 0)
 assert abs(area-g['area_mm2'][h])<1e-9
 loc=g['local_centroids_m'][h]
 assert math.dist(loc,[(5*x-147.5)/1000,((5*y-47.5) if area!=20 else (-18 if y==6 else 18))/1000,-.05])<1e-12
 pt=[u+v for u,v in zip(loc,b['footprint_world'][i],strict=True)]
 if i==0:assert math.dist(pt,q['contact_xyz_m'][j])<1e-12
 assert f[:2]==[0,0] and f[2]>=0 and (f[2]==0 or (i==0 and area>0))
 w.writerow([h,'LR'[i],j,x,y,area,*loc,*(pt if i else q['contact_xyz_m'][j]),('D-F0+S13.local' if i else 'S13.result'),*f])
assert sum(f[2]>0 for f in g['grid'])==142
assert abs(math.fsum(f[2] for f in g['grid'])-147.15)<1e-10
with (base/'F0_map.csv').open('xb') as w:w.write(buf.getvalue().encode())
print('1440, L 720 original R 720 derived, 142 loaded. t not inherited')
