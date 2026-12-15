from pathlib import Path
import json,numpy as np,csv
d=Path(__file__).parent
old=set(int(r['index']) for r in csv.DictReader((d.parent/'M4E_20261214/contact_risk.csv').open(encoding='utf-8-sig')))
assert len(old)==32
def clip(p,k,c,s):
 a=[]
 for i,x in enumerate(p):
  y=p[i-1]
  if (x[k]-c)*s>=0:a.append(x)
  z=p[(i+1)%len(p)]
  if (x[k]-c)*(z[k]-c)<0:a.append(x+(z-x)*((c-x[k])/(z[k]-x[k])))
 return a
def part(p,x,y):
 for k,c,s in [(0,x,1),(0,x+5,-1),(1,y,1),(1,y+5,-1)]:
  p=clip(p,k,c,s)
  if len(p)<3:return np.zeros(3)
 a=np.array(p);b=np.roll(a,-1,axis=0)
 w=a[:,0]*b[:,1]-a[:,1]*b[:,0]
 return np.sign(w.sum())*np.r_[w.sum()/2,w@(a+b)/6]
with (d/'sole.csv').open('w',encoding='utf-8-sig',newline='') as out:
 w=csv.writer(out);w.writerow('design cell expected_mm2 observed_mm2 error_mm2 centroid_error_mm was_cut'.split())
 for p in [d.parent/'M4F_20261214/CAD_225809/F_E_footplate.mesh.json',d/'CAD_102526/G_E_footplate.mesh.json']:
  mesh=np.array(json.loads(p.read_bytes())).reshape(-1,3,3)
  assert abs(mesh[:,:,2].min()+50)<1e-5
  base=mesh[(np.abs(mesh[:,:,2]+50)<1e-5).all(axis=1),:,:2]
  err=[];active=0;area=0
  for t in range(720):
   i,j=divmod(t,20);x,y=5*i-150,5*j-50
   ref=(20 if j in (6,13) else 0) if i<4 and 6<=j<=13 else 25
   cy=np.sign(y+2.5)*18 if ref==20 else y+2.5
   a,b,c=sum(part(q,x,y) for q in base)
   ce=np.hypot(b/a-x-2.5,c/a-cy) if ref else None
   err.append((abs(a-ref),ce or 0));active+=int(a>1e-4);area+=a
   w.writerow([p.name[0],t,ref,a,a-ref,ce,int(t in old)])
  print(p.name,len(base),active,area,np.max(err,axis=0))
  assert active==696 and np.max(err)<1e-4
