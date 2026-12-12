import json,shutil,math,hashlib
from pathlib import Path
import numpy as np
wd=Path.cwd()
reg=json.loads((wd.parent/'A_E0原生刚体注册与双侧接口.json').read_text('utf8'))
lower=json.loads(Path(reg['lower_source']).read_text('utf-8-sig'))
dest=wd/'Native'/'Parts'
dest.mkdir(parents=True,exist_ok=True)
components=[];parts=[];manifest={}
arr=np.array
def tf(R,p):return list(arr(R).T.flatten())+list(arr(p)*.001)+[1,0,0,0]
def unit(x):return x/np.linalg.norm(x)
def basis(z,x=None):
 z=unit(arr(z)); x=arr([1.,0,0]) if x is None else arr(x)
 if abs(unit(x)@z)>.99:x=arr([0,1.,0])
 x=unit(x-z*(z@x));return np.array([x,np.cross(z,x),z]).T
def inst(key,name,mat,cat):components.append(dict(key=key,name=name,tf=list(mat),category=cat))
def copy(src):
 s=Path(src);t=dest/s.name
 if not t.exists():shutil.copyfile(s,t)
 manifest[s.name]={'source':str(s),'sha256':hashlib.sha256(t.read_bytes()).hexdigest()}
 return s.stem
def put_new(k,shapes,mat,cat):
 name=k.replace('.','_')
 parts.append(dict(name=name,shapes=shapes))
 inst(k,name,mat,cat)
def cyl(z,r,h,x=0.,y=0.,sign='+'):return [sign,'cyl',x,y,z,0,0,1,r,h]
def segment(k,a,b,r,cat):
 a=arr(a);b=arr(b);v=b-a;put_new(k,[cyl(0,r,np.linalg.norm(v))],tf(basis(v),a),cat)
idtf=tf(np.eye(3),[0,0,0])
# Body represented by two hip datums and their shared transverse installation rail.
segment('Body.hip_reference',[0,-125,800],[0,125,800],9,'数学代理')
am={'footplate':'sole_frozen','sole_pedestal':'sole_pedestal','carrier':'carrier','CPE_seat':'upstream_seat','Roll_axis':'roll_pin','Pitch_axis':'pitch_pin','Roll_bearing_positive':'roll_eye','Pitch_bearing_positive':'pitch_eye','wheel':'main_tire','aux_wheel':'aux_rotor','aux_axle':'aux_pin','C':'joint_C','CPE':'CPE','DP':'DP'}
for side,s in reg['E0'].items():
 key=lambda x:side+'.'+x
 for k,upper in s['upper'].items():inst(key(k),copy(upper['source']),tf(upper['R_world_from_part'],upper['origin_world_mm']),'占用包络' if k.startswith('M') else '正式设计零件')
 row=next(z for z in lower['cad_native'] if z['id']==s['lower_id'])
 sm=next(q for q in lower['cad_native'] if q['id']==f'AA2_Frozen_C_{side}_balanced_2_{side}_000_{side}_reduced')
 refs={Path(z).stem:z for z in sm['refs']+row['refs']}
 for k,n in am.items():
  if k not in s['lower_transform_api']:
   sm=next(q for q in lower['cad_native'] if q['id']==f'AA2_Frozen_C_{side}_balanced_2_{side}_000_{side}_reduced')
   if k in sm['bodies']:mat=sm['bodies'][k]['transform']
   else:
    # Signed E0 references share the same global orientation across both physical sides.
    anchor=reg['E0']['L']['lower_transform_api'][k]
    mat=anchor.copy();mat[10]+=.25
  else:mat=s['lower_transform_api'][k]
  inst(key(k),copy(refs['AA2_'+n]),mat,'简化功能实体')
 g={k:arr(v) for k,v in s['geometry'].items()}; O,U,V,F=g['O'],g['U'],g['V'],g['F']
 hip=arr(s['hip_origin_world_mm'])
 segment(key('OC'),hip,g['C'],5,'简化功能实体')
 segment(key('OD'),hip,g['D'],5,'简化功能实体')
 midpoint=O.mean(axis=0); cpez=unit(g['E']-g['C'])
 for i,(lo,hi) in enumerate(((224,228),(230,234)),1):
  put_new(key('clamp'+str(i)),[cyl(lo-229,9,hi-lo),cyl(lo-229-.5,6,hi-lo+1,sign='-')],tf(basis(cpez),F),'简化功能实体')
 # Radial connection and transverse support, visual proxy only.
 segment(key('bridge'),F,midpoint,4,'占用包络')
 segment(key('bridge_cross'),O[0],O[1],3,'占用包络')
 for h,(o,u,v,ax) in enumerate(zip(O,U,V,s['output_axes_world']),1):
  ax=arr(ax); prefix=key('N'+str(h)+'_');d=u-o
  segment(prefix+'case',o-36*ax,o-6*ax,14,'占用包络')
  segment(prefix+'shaft',o-10*ax,o+3*ax,3.5,'简化功能实体')
  segment(prefix+'crank',o,u,3.5,'简化功能实体')
  rodAxis=unit(v-u)
  segment(prefix+'rod',u,v,4,'简化功能实体')
  for label,center in [('U',u),('V',v)]:
   put_new(prefix+label+'eye',[cyl(-4,7,8),cyl(-5,3,10,sign='-')],tf(basis(ax),center),'简化功能实体')
   segment(prefix+label+'pin',center-6*ax,center+6*ax,3,'简化功能实体')
(wd/'B_实例表.json').write_text(json.dumps(components,ensure_ascii=False,indent=1),'utf8')
(wd/'B_来源指纹.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=1),'utf8')
with (wd/'B_实例.tsv').open('w',encoding='utf8') as f:
 for c in components:print(c['key'],c['name'],*c['tf'],c['category'],sep='\t',file=f)
with (wd/'B_简化几何.tsv').open('w',encoding='utf8') as f:
 for p in parts:
  print('part',p['name'],sep='\t',file=f)
  for s in p['shapes']:print(*s,sep='\t',file=f)
print('instances',len(components),'functional shapes',len(parts))