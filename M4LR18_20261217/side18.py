from build18 import *
from audit17 import write
from baseL import fmodel,obj,gap,pts
from math import pi
f={k:q for k,(q,x) in loadset("L18C_E0").items()}
mesh={k:np.array(g.mesh(q)).reshape(-1,3)for k,q in f.items()}
bb={k:np.stack((v.min(0),v.max(0)))for k,v in mesh.items()}
cache={}
def bbox(v):return np.stack((v.min(0),v.max(0)))
out=[];checks=[]
for k in keys:
 T=axis(*k);a,b=dims(k)
 # hypothetical right angle head, with straight axial tip reach to t=12
 for half,leny,dz in [(7,55,10),(9,100,14)]:
  h=g.block(-half,-2,a-12-dz,2*half,leny+2,dz)
  m=np.array(g.mesh(h)).reshape(-1,3); model=fmodel(m)
  group=[]
  for deg in range(0,360,15):
   c=cos(radians(deg));s=sin(radians(deg))
   U=T@np.array([[c,-s,0,0],[s,c,0,0],[0,0,1,0],[0,0,0,1]])
   tool=obj(model,U)
   box=bbox(pts(m,U))
   obs=[];near=[]
   for i,j in bb.items():
    if np.max([box[0]-j[1],j[0]-box[1]])>5:continue
    if i not in cache:cache[i]=obj(fmodel(mesh[i]),np.eye(4))
    dist=gap(tool,cache[i])[0]
    obs.append((dist,i))
    if dist<3:near.append(i)
   dist,item=min(obs,default=(5,'none'));dist=min(5,dist)
   row=dict(k=k,half=half,reach=leny,depth=dz,deg=deg,dist=dist,item=item)
   out.append(row);group.append((dist,deg,U,near))
  dist,deg,U,near=max(group,key=lambda t:t[0]);q=g.tx(h,U)
  for i in near:
   checks.append(dict(k=k,half=half,deg=deg,item=i,volume=common6(f[i],q),d=g.dist(f[i],q)))
  print(k,half,deg,dist,len(near),flush=True)
write('side',out)
if checks:write('sideCheck',checks)
