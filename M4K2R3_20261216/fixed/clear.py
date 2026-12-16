from integrate import *
import fixed4 as a
from reinforce import rib
def store(q,r):
 with (a.folder/q).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
if __name__=='__main__':
 b=a.local();m=a.motor4()
 pieces={**{k:v for k,v in b.items() if k!='MetalPlate'},**{str(i):v for i,v in enumerate(m)}}
 exact=[]
 for i,(k,v) in enumerate(list(pieces.items())[:2]):
  for l,o in list(pieces.items())[i+1:]:
   cc=g.BRepAlgoAPI_Common(v,o);assert cc.IsDone()
   vol=sum(abs(g.mass(c))for c in g.walk(cc.Shape(),g.TopAbs_SOLID))
   rr=gap(obj(fmodel(g.mesh(v)),np.eye(4)),obj(fmodel(g.mesh(o)),np.eye(4)))[0]
   exact.append(dict(a=k,b=l,vol=vol,mesh_d=rr));print(exact[-1],flush=True)
 store('same.csv',exact)
 parts=items()
 for k in parts:
  if k[0]=='B':parts[k]=rib(k[1],int(k[2]))
 models={k:fmodel(g.mesh(s)) for k,s in parts.items()}
 models.update({k:fmodel(s) for k,s in fixed.items()})
 for j in 'CD':
  for i in (2,3):
   x=min(pair(j));models['H'+j+str(i)]=fmodel(g.mesh(ax(x-5,x+31.4,8.5)))
 wm={k:fmodel(g.mesh(v)) for k,v in list(pieces.items())[:2]}
 rows=[]
 for scene,t in scenes.items():
  for side in 'LR':
   trm=tr(t,side,models);ob={k:obj(v,trm[k]) for k,v in models.items()}
   for n in range(1,5):
    for nm,mod in wm.items():
     u=obj(mod,ms(t,side,n,phase[n]))
     for k,v in ob.items():
      r,_=gap(u,v);rows.append(dict(scene=scene,side=side,motor=n,part=nm,other=k,d=r))
 store('dist.csv',rows)
 for nm in wm:print(min([r for r in rows if r['part']==nm],key=lambda q:q['d']),flush=True)
 for k,v in list(pieces.items())[:2]:
  f=a.folder/(k+'.step');w=g.STEPControl_Writer();assert int(w.Transfer(v,g.STEPControl_AsIs))==1 and int(w.Write(str(f)))==1
  rr=g.read(f);print(k,g.mass(v),g.mass(v)*.0027,g.mass(rr)-g.mass(v),g.BRepCheck_Analyzer(rr).IsValid(),flush=True)
