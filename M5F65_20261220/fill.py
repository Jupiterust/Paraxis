from aligned import *
if __name__=='__main__':
 inp=load(p/'stat_in.npz');plan=rows(p/'plan.csv');a=rows(q/'plan.csv')
 fail=[j for j in range(221) if not(p/f'stat/{j}.npz').exists()]
 raw0={int(r['tick']):i for i,r in enumerate(a)if r['shift']=='0'}
 ref={int(r['tick']):i for i,r in enumerate(a)if r['shift']=='-3.5'}
 updates=[]
 for j in fail:
  if j>=188:continue
  l=max(k for k in range(j)if (p/f'stat/{k}.npz').exists())
  h=min(k for k in range(j+1,221)if(p/f'stat/{k}.npz').exists())
  if plan[l]['lo']==plan[j]['lo']:
   t=float(plan[j]['h']);t0=float(plan[l]['h']);t1=float(plan[h]['h'])if plan[h]['lo']==plan[l]['lo']else 1.
   x=(t-t0)/(t1-t0)
  else:x=(j-l)/(h-l)
  v,w=[load(p/f'stat/{i}.npz')for i in (l,h)]
  for k in ('x','b'):inp[k][j]=(1-x)*v[k]+x*w[k]
  updates.append(j)
 for i in [8]:
  j=int(a[i]['j']);v,w=[load(q/f'A/{k}.npz')for k in [6,10]]
  t0,t,t1=[float(a[k]['h'])for k in [6,8,10]]
  for k in ('x','b'):inp[k][221]=v[k]+(w[k]-v[k])*(t-t0)/(t1-t0)
  plan[221]=plan[j].copy()
  for k in ('q1','q7'):plan[221][k]=float(plan[j][k])+3.5
  plan[221]['tick']=1732;plan[221]['shift']=0
  updates.append(221)
 g=np.load(p/'grid.npy');g[221]=g[47]
 save(p/'B_plan.csv',plan);np.save(p/'B_grid.npy',g)
 np.savez(p/'B_in.npz',ids=updates,**inp)
 code=(p/'run.py').read_text().replace('exec(s[:',"""s=s.replace("np.load('grid.npy')","np.load(mode+'_grid.npy')").replace("rows('plan.csv')","rows(mode+'_plan.csv')")
exec(s[:""").replace('range(batch,len(work62),batches)',"given['ids'][batch::batches]")
 (p/'sparse.py').write_text(code)
 (base/'sparse.ps1').write_text((base/'solve.ps1').read_text('utf-8-sig').replace('run.py','sparse.py'))
 print(updates)
