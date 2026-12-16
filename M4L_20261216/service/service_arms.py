from base import *
import sys
sys.path.insert(0,'..')
import baseL as parent
d=parent.sims()
K=[k for k in d if k[0] in 'ABCDHS']
a={k:mdl(d[k])for k in K}
xy={k:np.array(g.mesh(d[k])).reshape(-1,3) for k in K}
U={};rows=[]
for name,v in T.items():
 # Separate cable unplug, then slide; plate radial slide bounded by swept cuboids in world.
 h=v[1,1];Y=v[1,3]
 sizes=np.array(g.mesh(plate)).reshape(-1,3)@v[:3,:3].T
 m=max(np.linalg.norm(sizes[:,[0,2]],axis=1));assert m<58.1,m
 V={'ax3':probe(3),'rad45':probe(0,45,3)}
 V.update({'t'+str(i):tool(i,8 if name in ['L3','R4'] else 20)for i in range(6)})
 J=[Y-h*48.5,Y-h*46.5]
 for n,t in {'+X':(125.,0.),'-X':(-125.,0.),'+Z':(0.,125.),'-Z':(0.,-125.)}.items():
  X,Z=t;b=g.block(-58.1+min(0,X),min(J),-58.1+min(0,Z),116.2+abs(X),2,116.2+abs(Z))
  V[n]=g.tx(b,np.linalg.inv(v))
 U[name]={k:(mdl(v1),np.array(g.mesh(v1)).reshape(-1,3))for k,v1 in V.items()}
for scene,t in scenes.items():
 arm={}
 for side in 'LR':
  for k,v in parent.poses(t,side,d).items():
   if k not in K:continue
   cloud=parent.pts(xy[k],v)
   arm[side+'_'+k]=(cloud.min(0),cloud.max(0),obj(a[k],v))
 lo=np.stack([x[0] for x in arm.values()]);hi=np.stack([x[1] for x in arm.values()])
 for name,v in T.items():
  for key,(probe1,cloud)in U[name].items():
   pts=parent.pts(cloud,v);mn,mx=pts.min(0),pts.max(0)
   r=np.linalg.norm(np.maximum(np.maximum(mn-hi,lo-mx),0),axis=1)
   nearest=None;gap1=1e9
   for ix in np.argsort(r):
    if r[ix]>=gap1:break
    p=list(arm)[ix];w=arm[p][2]
    gap2=gap(obj(probe1,v),w)[0]
    if gap2<gap1:gap1=gap2;nearest=p
   rows.append(dict(scene=scene,motor=name,probe=key,arm=nearest,mesh=gap1))
 print(scene,len(rows),flush=True)
write('arms',rows)
for name in T:
 print(name,{k:round(min(r['mesh']for r in rows if r['motor']==name and r['probe']==k),3) for k in U[name]})
