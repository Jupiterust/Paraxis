from integrate import *
a=items()
for j in 'CD':
 for i in (2,3):
  for k,v in kit(j).items():a['H'+j+str(i)+k]=v
rows=[];vs={k:np.array(g.mesh(z)).reshape(-1,3) for k,z in a.items()}
for j in 'CD':
 for i in (2,3):
  k='B'+j+str(i);v=a[k];w=kit(j)['b0']
  print(k,valid(v),g.mass(g.BRepAlgoAPI_Common(v,w).Shape()),flush=True)
# axial parts are all coaxial and invariant to rotation. inspect one complete span against external components
for k in list(vs):
 if k.startswith('H'):del vs[k]
for j in 'CD':
 for i in (2,3):
  x=min(pair(j));vs['H'+j+str(i)]=np.array(g.mesh(ax(x-5,x+31.4,8.5))).reshape(-1,3)
for m in range(1,5):vs['M%d_2'%m]=np.vstack([np.load('part%d.npy'%i) for i in range(4)])
vs.update(fixed);mods={k:fmodel(v) for k,v in vs.items()}
for scene,t in scenes.items():
 for side in 'LR':
  d=tr(t,side,vs);ob={k:obj(mods[k],d[k]) for k in vs}
  for k in ob:
   if not k.startswith('H'):continue
   for l in ob:
    if (l[0]=='H' and l<=k) or l[1:]==k[1:]:continue
    r,_=gap(ob[k],ob[l]);rows.append(dict(scene=scene,side=side,k=k,l=l,d=r))
save("pins.csv",rows);print(len(rows),min(rows,key=lambda r:r['d']))
scan('fitD',items())
