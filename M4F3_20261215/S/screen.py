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
 for line in (d/('r_F0_'+side+'.tsv')).read_text().splitlines():
  n,t,*v=line.split('\t');v=np.array(v,float)
  M=v[:9].reshape(3,3).T;P=v[9:12]*1000
  if n.startswith('E_'):n='K_'+n
  m,vert=model(n);move=0;group='fixed'
  if t in ('footplate','carrier','roll','rollb1','rollb-1','pitch','pcap','rcap'):
   mobile=t=='footplate';group='sole' if mobile else 'mid'
   U=R@frameS(ref).T if mobile else ry(g['p']-ref['p'])
   P=U@(P-ry(ref['p'])@H)+ry(g['p'])@H;M=U@M
   move=e*np.max(norm(vert@M.T+P-ry(g['p'])@H,axis=1))+14*g['dp'] if mobile else g['dp']*np.max(norm(vert@M.T+P,axis=1))
  if n.startswith('D_') or n in ('K_E_pin','K_E_collar'):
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
    if not up and n=="D_Seat":relative[t]=np.max(abs(vert)@np.array([h,h+ez,ez])+norm(vert,axis=1)*e)
    move=er+np.max(abs(vert[:,0]))*h+np.max(abs(vert[:,1]))*(ez+h)+np.max(abs(vert[:,2]))*ez
   else:
    group='crank'+str(j) if up else 'sole'
    M=frame(O-U if up else -R@Z,sg*(Y if up else R@Y))
    off=(7.15 if n=='D_Clip' else 3.55 if n=='K_E_collar' else 0)*(-1 if t.endswith('-1') else 1)
    P=eye+off*M[:,2]
    move=er+(2*sin(asin((er+1e-6)/norm(U-O))/2) if up else e)*(abs(off)+np.max(norm(vert,axis=1)))
   if k.startswith('F0') or k.startswith('S1'):assert norm(P-v[9:12]*1000)<1e-6 or k.startswith('S1')
  if n in ('K_E_shaft','K_E_crank','K_E_lock','K_E_retain','K_E_washer'):
   j=int(t[1])-1;c=g['channels'][j];U,O=map(np.array,[c['U'],c['O']])
   group='crank'+str(j);sg=(1 if side=='L' else -1)*(1-2*j)
   M=frame(O-U,sg*Y);P=U if n=='K_E_crank' else O
   move=2*sin(asin((c['Urad']+1e-6)/norm(U-O))/2)*np.max(norm(vert@M.T+P-O,axis=1))
  if k.startswith(('F0','S1')):
   assert (norm(M-endpoint[t][0])<1e-7 or (t in ('pitch','pcap') and norm(M[:,1]-endpoint[t][0][:,1])<1e-9) or (t in ('roll','rcap') and norm(M[:,0]-endpoint[t][0][:,0])<1e-9)) and norm(P-endpoint[t][1])<1e-6,(t,k,P,endpoint[t][1])
  pts=vert@M.T+P
  yield t,n,group,move,pts.min(0),pts.max(0),fcl.CollisionObject(m,fcl.Transform(M,P))

fits=[{'K_E_pitch','K_E_portal'},{'K_E_pitch','K_E_flange'},{'K_E_roll','K_E_rollb'},{'K_E_shaft','K_E_support'},{'K_E_shaft','K_E_case'},{'D_Ball','D_Race'}]
def family(a,b):
 if 'K_E_portal' in (a,b) or 'K_E_pitch' in (a,b):
  return 'pitch_rod' if any(v in (a,b) for v in ('D_Tube','D_Bond','D_Seat')) else 'pitch'
 if 'K_E_footplate' in (a,b):return 'plate'
 if a.startswith('D_') and b.startswith('D_'):return 'link'
 if any(x in (a,b) for x in ('K_E_case','K_E_support','K_E_shaft','K_E_lock','K_E_washer','K_E_retain')):return 'output'
 return 'other'
pairs=[];stats={};result=[];warn=[];focused=[]
for k in geom:
 if not k.startswith(('leaf_','F0','S1')):continue
 endpoint={};relative={}
 if not k.startswith('leaf_'):
  for r in (d/('r_'+k+'.tsv')).read_text().splitlines():
   a,b,*q=r.split('\t');q=np.array(q,float);endpoint[b]=(q[:9].reshape(3,3).T,q[9:12]*1000)
 if k=="S1_R":print("before S1_R",stats)
 data=list(layout(k));assert len(data)==79
 best={}
 for (t,n,g,x,a,b,m),(u,o,h,y,c,f,j) in itertools.combinations(data,2):
  fam=family(n,o)
  movement=x+y+1e-5
  if {n,o}=={"D_Seat","K_E_footplate"} and (t in relative or u in relative):movement=relative[t if t in relative else u]+1e-5
  lower=norm(np.maximum(np.maximum(a-f,c-b),0))
  if g==h:reason='rigid'
  elif {n,o} in fits and (not t.startswith('N') or t[:2]==u[:2] and (n!='D_Ball' and o!='D_Ball' or t[:4]==u[:4])):reason='fit'
  elif lower-movement>4 and fam!='pitch_rod':reason='aabb'
  else:reason='fcl'
  stats[reason]=stats.get(reason,0)+1
  if reason!='fcl':continue
  dist=fcl.distance(m,j,fcl.DistanceRequest(),fcl.DistanceResult())
  assert np.isfinite(dist)
  row=dict(case=k,family=fam,A=t,B=u,mesh_mm=max(0,dist),motion_mm=movement,screen_mm=max(0,dist)-movement)
  pairs.append(row)
  if fam=='pitch_rod':focused.append(row)
  if fam not in best or best[fam]['screen_mm']>row['screen_mm']:best[fam]=row
  if row['screen_mm']<=.2:warn.append(row)
 result.extend(best.values())
for name,rows in [('pairs',pairs),('mesh_min',result),('mesh_review',warn),('focus',focused)]:
 with (cad/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(result[0]));w.writeheader();w.writerows(rows)
(cad/'mesh_count.json').write_text(json.dumps(stats,indent=2))
assert sum(stats.values())==38*3081
print(stats,len(warn))
for f in sorted(set(r['family'] for r in result)):
 print(min([r for r in result if r['family']==f],key=lambda r:r['screen_mm']))
print(sorted(set((r['A'],r['B']) for r in warn if r['screen_mm']<=0))[:40])




