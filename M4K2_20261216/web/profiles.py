from pathlib import Path
import json,sys,csv,hashlib
import numpy as np
from math import hypot,sin,cos,sqrt,pi
K=Path('E:/Paraxis/M4K_20261216')
P=Path(__file__).resolve().parent
def put(f,rows):
 with (P/f).open('w',encoding='utf-8-sig',newline='') as out:
  w=csv.DictWriter(out,list(rows[0])); w.writeheader();w.writerows(rows)
def read(f):return list(csv.DictReader((K/f).open(encoding='utf-8-sig')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert sha(K/'SHA256.txt')=='D675092981E91390E5D8D3D905574D6F28931099C83A2BC9A8A564D1F64BEB28'
inputs={n:h for h,n in (r.split('  ',1) for r in (K/'SHA256.txt').read_text().splitlines())}
for k in ['src.py','bridge_pose.csv','reactions.csv','wide.csv','shaft/affine.csv','closure.csv','bridge.py']:assert sha(K/k)==inputs[k]
sys.path.insert(0,str(K))
from src import frame,world,scenes
def rx(a):
 c,h=np.cos(a),np.sin(a);return np.array([[c,-h,0],[h,c,0],[0,0,1]])
def frame_local(p):
 h=np.array([0,float(p['y']),float(p['z'])])/24
 x=np.array([1.,0.,0.]);return np.array([x,h,np.cross(x,h)]).T
def points(p):
 t=scenes[p['scene']];o,r,th=frame(t,p['side'])
 return ((world(t,p['k'])-o)@r@rx(th if p['arm']=='D' else 0)@frame_local(p)).reshape(-1,3,3)
def slice_at(t,u):
 lt=t[:,:,1]<u;t=t[lt.any(1)&~lt.all(1)]
 lines=[]
 for row in t:
  pts=[]
  for i in range(3):
   a,b=row[i-1],row[i]
   if (a[1]<u)!=(b[1]<u):
    pts.append((a+(b-a)*(u-a[1])/(b[1]-a[1]))[[0,2]])
  lines.append(pts)
 arr=np.array(lines)
 if len(arr)==0:return []
 # trace loops by closest end, tolerating mesh seam round-off
 loops=[]
 while len(arr):
  loop=list(arr[0]);arr=arr[1:]
  while np.linalg.norm(loop[-1]-loop[0])>1e-5:
   d=np.linalg.norm(arr-loop[-1],axis=2)
   if d.min()>.001:raise RuntimeError((u,d.min()))
   i,j=np.unravel_index(d.argmin(),d.shape);loop.append(arr[i,1-j]);arr=np.delete(arr,i,axis=0)
  if len(loop)>3:loops.append(np.array(loop[:-1]))
 return loops
def section(poly):
 x,y=poly.T;b=np.roll(x,1);d=np.roll(y,1);q=x*d-y*b
 A=sum(q)/2;xc=sum((x+b)*q)/(6*A);yc=sum((y+d)*q)/(6*A)
 xx=sum((x*x+x*b+b*b)*q)/12-A*xc*xc; yy=sum((y*y+y*d+d*d)*q)/12-A*yc*yc
 xy=sum((x*d+y*b+2*x*y+2*b*d)*q)/24-A*xc*yc
 return abs(A),np.array([xc,yc]),np.array([[xx,xy],[xy,yy]])*np.sign(A)
profiles=read('bridge_pose.csv')[:4]
if __name__=='__main__':
 for p in profiles:
  t=points(p);print(p['k'],t[:,:,1].max())
  for u in range(14,85,4):
   print(u, [np.round([a,*c,*np.linalg.eigvalsh(I),*np.ptp(poly,axis=0)],1) for poly in slice_at(t,u) for a,c,I in [section(poly)]])
