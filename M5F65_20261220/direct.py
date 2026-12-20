from aligned import *
v=load(prev/'drive/safe_loads.npz');a=rows(q/'plan.csv')
z=load(q/'A_in.npz')
targets=[]
for j,r in enumerate(a):
 if int(r['tick'])not in [1733,4657]:continue
 t=int(r['tick'])
 s=load(q/f'A/{j}.npz')
 for k in ('x','b'):z[k][j]=s[k]
 targets.append(j)
for n in [17,19]:
 for j in targets:
  t=int(a[j]['tick']);window=2 if t<2000 else 3
  FB=v[f'N{n}_799_899W{window}'][t-(1686 if window==2 else 3081)]
  F=FB[:,:3];B=FB[:,3:]
  s=load(q/f'A/{j}.npz')
  z['input'][j]=np.r_[F.ravel(),B.ravel(),(B+np.cross(s['center']-s['cg'],F)).sum(0)]
 np.savez(q/f'L{n}_in.npz',ids=targets,**z)
(q/'dyn.py').write_text((q/'run.py').read_text().replace('range(batch,len(work62),batches)',"given['ids'][batch::batches]"))
(base/'dyn.ps1').write_text((base/'aligned.ps1').read_text().replace('run.py','dyn.py'))
print(targets)
