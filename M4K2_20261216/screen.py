from assemblyE import *
tri=json.loads(Path('meshE.json').read_text())
models={k:fmodel(v) for k,v in tri.items()}
arms={n for n in tri if n.endswith(('L2','L3'))}
fixed={n for n in tri if n not in arms}
top={k:fmodel(meshes[k]) for k in roles if k[2:] not in arms}
rows=[]
for n,t in scenes.items():
 objlist={k:obj(v,xf(rot(t,k),1000*t[k][9:12])) for k,v in top.items()}
 for side in 'LR':
  matrices0=matrices(t,side,arms,fixed)
  for k,m in models.items():objlist[side+'.'+k]=obj(m,matrices0[k])
 for k,a in objlist.items():
  if k[2:] not in fixed:continue
  for l,b in objlist.items():
   if l[2:] in fixed and (l[0]==k[0] or l>k):continue
   if l[2:] in arms and k[0]==l[0] and k[2:] in ['C_b2','C_b3','D_b2','D_b3'] and l[2:]==name(k[2],int(k[-1]))[2:]:continue
   dg,_=gap(a,b)
   rows.append(dict(scene=n,k=k,l=l,d=dg))
save('clearE.csv',rows)
print(len(rows),min(rows,key=lambda r:r['d']),sum(r['d']<=0 for r in rows))
print([r for r in rows if r['d']<=0][:6])
for k in ('M','L','G','B'):
 x=[r for r in rows if r['l'][2:].startswith(k)]
 if x:print(min(x,key=lambda r:r['d']))
