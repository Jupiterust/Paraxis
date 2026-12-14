"""Mesh separation screen. Needs numpy and python-fcl 0.7.0.11, works on an archive copy."""
import json,math,csv,sys,itertools
from math import sin,cos,asin
from pathlib import Path
import numpy as np, fcl
d=Path(__file__).resolve().parent
cad=d/sys.argv[1]
from numpy.linalg import norm
def unit(x):return x/norm(x)
def frame(x,z):
 y=unit(np.cross(z,x));return np.column_stack((np.cross(y,z),y,z))
Y,Z=np.eye(3)[1:]
def ry(p):return np.array([[cos(p),0,-sin(p)],[0,1,0],[sin(p),0,cos(p)]])
def rx(r):return np.array([[1,0,0],[0,cos(r),sin(r)],[0,-sin(r),cos(r)]])
geom=json.loads((d/'geometry.json').read_bytes())
cache={}
def model(n):
 if n not in cache:
  v=np.array(json.loads((cad/(n+'.mesh.json')).read_bytes()),float).reshape(-1,3)
  assert len(v)>0
  m=fcl.BVHModel();m.beginModel(len(v)//3,len(v));m.addSubModel(v,np.arange(len(v)).reshape(-1,3));m.endModel()
  cache[n]=(m,v)
 return cache[n]
def layout(k):
 side=k[-1];g=geom[k];ref=geom['F0_'+side]
 def frameS(u):return ry(u['p'])@rx(u['r'])
 R=frameS(g);e=g['dr']+g['dp'];H=14*Z
 for line in (d/('F0_'+side+'.tsv')).read_text().splitlines():
  n,t,*v=line.split('\t');v=np.array(v,float)
  M=v[:9].reshape(3,3).T;P=v[9:12]*1000
  if cad.name=='CAD_215942':n={'AA2_pitch_pin':'B_short_pitch','AA2_upstream_seat':'B_short_seat'}.get(n,n)
  m,vert=model(n);move=0;group='fixed'
  if t in ('footplate','sole_pedestal','carrier','Roll_bearing_positive','Roll_axis','yaw_key'):
   mobile=t in ('footplate','sole_pedestal');group='sole' if mobile else 'mid'
   U=R@frameS(ref).T if mobile else ry(g['p']-ref['p'])
   P=U@(P-ry(ref['p'])@H)+ry(g['p'])@H;M=U@M
   move=e*np.max(norm(vert@M.T+P-ry(g['p'])@H,axis=1))+14*g['dp'] if mobile else g['dp']*np.max(norm(vert@M.T+P,axis=1))
  if n.startswith('D_'):
   j=int(t[1])-1; c=g['channels'][j];U,V,O=map(lambda a:np.array(c[a]),['U','V','O'])
   sg=(1 if side=='L' else -1)*(1-2*j)
   up=t[3]=='U' or t.endswith('Tube')
   eye=U if up else V;er=c['Urad'] if up else c['Vrad']
   if n in ['D_Seat','D_Race','D_Bond','D_Keeper','D_Tube']:
    group='rod'+str(j)
    x=np.array(c['n']);z=np.array(c['bore'])
    M=frame(x if up else -x,z);P=eye
    a=Y;b=R@Y;h=2*sin(c['dn']/2)
    A=a-(a@x)*x;B=b-(b@x)*x
    gap=h/(norm(A)-h)+(h+e)/(norm(B)-h-e)
    ez=gap/(norm(unit(A)+unit(B))-gap)
    move=er+np.max(abs(vert[:,0]))*h+np.max(abs(vert[:,1]))*(ez+h)+np.max(abs(vert[:,2]))*ez
   else:
    group='crank'+str(j) if up else 'sole'
    M=frame(O-U if up else -R@Z,sg*(Y if up else R@Y))
    off=(7.15 if n=='D_Clip' else 3.55 if n=='D_Collar' else 0)*(-1 if t.endswith('-1') else 1)
    P=eye+off*M[:,2]
    move=er+(2*sin(asin((er+1e-6)/norm(U-O))/2) if up else e)*(abs(off)+np.max(norm(vert,axis=1)))
   if k.startswith('F0') or k.startswith('S1'):assert norm(P-v[9:12]*1000)<1e-6 or k.startswith('S1')
  pts=vert@M.T+P
  yield t,n,group,move,pts.min(0),pts.max(0),fcl.CollisionObject(m,fcl.Transform(M,P))
def skip(t,n,g,u,o,h):
 if not(n.startswith('D_') or o.startswith('D_')):return 'host'
 if t[:2]!=u[:2]:return ''
 s={n,o}
 if s=={'D_Base','AA2_sole_frozen'}:return 'mount'
 if s=={'D_Crank',t[:2]+'_shaft'}:return 'shaft'
 if g==h and g.startswith('rod'):return 'internal'
 if t[3]==u[3] and n.startswith('D_') and o.startswith('D_'):
  if s in ({'D_Ball','D_Race'},{'D_Pin','D_Clip'},{'D_Ball','D_Pin'},{'D_Pin','D_Collar'},{'D_Pin','D_Base'},{'D_Pin','D_Crank'}):return 'fit'
  if g==h:return 'stack'
 return ''
stats={};result=[];warn=[];focused=[]
for k in geom:
 if not k.startswith(('leaf_','F0','S1')):continue
 data=list(layout(k)); assert len(data)==68
 best={};nc=0
 for (t,n,g,x,a,b,m),(u,o,h,y,c,f,j) in itertools.combinations(data,2):
  reason=skip(t,n,g,u,o,h)
  if {n,o}=={'D_Base','AA2_sole_frozen'}:reason='mount'
  if t[:2]==u[:2] and (n=='D_Crank' and u.endswith('shaft') or o=='D_Crank' and t.endswith('shaft')):reason='shaft'
  if reason:stats[reason]=stats.get(reason,0)+1;continue
  if g==h and g=='sole' and (n.startswith('D_') and o.startswith('D_')) and t[:2]==u[:2]:
   stats['sole_rigid']=stats.get('sole_rigid',0)+1;continue
  family='cross' if (n.startswith('D_') and o.startswith('D_')) else 'host'
  if t[:4]==u[:4] and family=='cross':family='end'
  movement=(x+y if g!=h else 0)+1e-5
  lower=norm(np.maximum(np.maximum(a-f,c-b),0))
  if lower-movement>3 and not (t in ['CPE_seat','Pitch_axis'] and o in ['D_Tube','D_Seat','D_Bond']):stats['aabb_gt3']=stats.get('aabb_gt3',0)+1;continue
  nc+=1
  res=fcl.DistanceResult()
  dist=fcl.distance(m,j,fcl.DistanceRequest(enable_nearest_points=False),res)
  assert np.isfinite(dist)
  row=dict(case=k,family=family,A=t,B=u,mesh_mm=max(0,dist),box_motion_mm=movement,screen_mm=max(0,dist)-movement)
  if t in ('Pitch_axis','CPE_seat') and o in ('D_Tube','D_Seat','D_Bond'):focused.append(row)
  if family not in best or best[family]['screen_mm']>row['screen_mm']:best[family]=row
  if row['screen_mm']<=0.2:warn.append(row)
 result.extend(best.values())
 stats['fcl']=stats.get('fcl',0)+nc
for name,rows in [('mesh_min',result),('mesh_review',warn),('focus',focused)]:
 with (cad/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(result[0]));w.writeheader();w.writerows(rows)
(cad/'mesh_count.json').write_text(json.dumps(stats,indent=2))
assert sum(stats.values())==38*2278
print(stats,'review',len(warn))
for f in ['cross','host','end']:
 a=[x for x in result if x['family']==f]
 if a:print(min(a,key=lambda x:x['screen_mm']))
print(sorted(set((x['A'],x['B']) for x in warn if x['screen_mm']<=0))[:40])
