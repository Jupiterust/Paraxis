from integrate import *
# Casing-side flange coupon, no pins entering the motor. 340 deg port reserved.
def bracket():
 def c(r,l=-43.1,h=-40.1,x=0,z=0):return g.cyl(r,z,h-l,x,l,(0,1,0))
 b=g.cut(c(50),c(44,-44,-39))
 for deg in range(0,360,60):
  x,z=np.array([np.cos(np.deg2rad(deg)),np.sin(np.deg2rad(deg))])*53
  b=g.union(b,c(5.2,x=x,z=z));b=g.cut(b,c(1.7,-44,-39,x,z))
 return g.cut(b,c(5.5,-44,-39,49.803709,-18.127068))
if __name__=='__main__':
 b=bracket();print(valid(b),flush=True);output({'bracket':b},'Backring')
 body=readmotor();exact=[]
 for i,m in enumerate(body):
  v=g.BRepAlgoAPI_Common(b,m);assert v.IsDone()
  exact.append(dict(solid=i,gap=g.dist(m,b),vol=sum(abs(g.mass(t)) for t in g.walk(v.Shape(),g.TopAbs_SOLID))))
 print(exact,flush=True);save('rear_exact.csv',exact)
 from reinforce import rib
 parts=items()
 for k in parts:
  if k[0]=='B':parts[k]=rib(k[1],int(k[2]))
 models={k:fmodel(g.mesh(s)) for k,s in parts.items()}
 models.update({k:fmodel(s) for k,s in fixed.items()})
 for j in 'CD':
  for i in (2,3):
   x=min(pair(j));models['H'+j+str(i)]=fmodel(g.mesh(ax(x-5,x+31.4,8.5)))
 w=fmodel(g.mesh(b));rows=[];sp=[]
 for scene,t in scenes.items():
  for side in 'LR':
   trm=tr(t,side,models)
   ob={k:obj(v,trm[k]) for k,v in models.items()}
   for n in range(1,5):
    T=ms(t,side,n,phase[n]);u=obj(w,T)
    for k,v in ob.items():
     r,_=gap(u,v);rows.append(dict(scene=scene,side=side,motor=n,other=k,d=r))
    for l in range(n+1,5):
     r,_=gap(u,obj(w,ms(t,side,l,phase[l])));sp.append(dict(scene=scene,side=side,a=n,b=l,d=r))
 save('rear_fit.csv',rows);save('rear_pair.csv',sp)
 for r in (rows,sp):print(len(r),min(r,key=lambda q:q['d']))
