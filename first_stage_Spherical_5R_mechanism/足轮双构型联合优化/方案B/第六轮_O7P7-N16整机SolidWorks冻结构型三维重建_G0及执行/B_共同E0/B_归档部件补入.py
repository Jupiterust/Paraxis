from pathlib import Path
import json,shutil
import numpy as np
w=Path.cwd();dest=w/'Native'/'Parts';reg=json.loads((w.parent/'A_E0原生刚体注册与双侧接口.json').read_text('utf8'))
lib=Path(reg['lower_source']).parent/'Parts'
def norm(a):return a/np.linalg.norm(a)
def tf(z,p):
 z=norm(z);x=np.array([1.,0,0])
 if abs(z@x)>.99:x=np.array([0.,1,0])
 x=norm(x-z*(z@x));R=np.array([x,np.cross(z,x),z]);return list(R.flatten())+list(np.array(p)*.001)+[1,0,0,0]
col=[];parts=[]
def stock(role,pr,mat,cat):
 f=lib/(pr+'.SLDPRT')
 if not (dest/f.name).exists():shutil.copyfile(f,dest/f.name)
 col.append([role,pr,*mat,cat])
def cyl(role,a,b,r,cat):
 a=np.array(a);b=np.array(b);v=b-a;n=role.replace('.','_')+'_archive'
 col.append([role,n,*tf(v,a),cat]);parts.append([['part',n],['+','cyl',0,0,0,0,0,1,r,np.linalg.norm(v)]])
for side,e in reg['E0'].items():
 g={k:np.array(v) for k,v in e['geometry'].items()};prefix=side+'.';O,U,V,F=g['O'],g['U'],g['V'],g['F'];mid=O.mean(0);n=norm(mid-F)
 cyl(prefix+'bridge',F+n*8,F+n*24,2,'数学代理')
 for h,(o,ax) in enumerate(zip(O,e['output_axes_world']),1):
  ax=np.array(ax);role=prefix+'N'+str(h)+'_'
  cyl(role+'case',o-16*ax,o,10,'占用包络')
  cyl(role+'near',o+9*ax,o+15*ax,8,'占用包络')
  cyl(role+'far',o+27*ax,o+33*ax,8,'占用包络')
 m=e['lower_transform_api'];ref=reg['E0']['L']['lower_transform_api']
 def side_mat(k):
  if k in m:return m[k]
  a=ref[k].copy();a[10]+=.250;return a
 stock(prefix+'hub','AA2_hub',side_mat('wheel'),'简化功能实体')
 stock(prefix+'yaw_key','AA2_yaw_key',side_mat('footplate'),'简化功能实体')
 h=np.array(e['hip_origin_world_mm'])
 for tip in 'CD':
  stock(prefix+'O'+tip,'AA2_O'+tip,tf(g[tip]-h,h),'简化功能实体')
 a=side_mat('C').copy();a[9:12]=g['P']*.001;stock(prefix+'P','AA2_joint_P',a,'简化功能实体')
for f,data in [('B_补入实例.tsv',col),('B_补入外形.tsv',[r for group in parts for r in group])]:
 (w/f).write_text('\n'.join('\t'.join(map(str,r)) for r in data)+'\n','utf8')
print(len(col))