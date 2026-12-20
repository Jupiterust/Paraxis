from physics import *
src=Path('slower65.py').read_text('utf-8-sig')
exec(src[:src.index('t=dict(')].replace('def get(m,n)','def get(m,n,i)').replace('10/13+','i/m+'))
tab=rows(p/'C_plan.csv');g=np.load(p/'C_grid.npy');out=[];grid=[];data=[]
for n in (17,19):
 for off in (0,1):
  j=(239 if n==17 else 243)+off
  for i in (18,19,21,22):
   h=(i/26)**3*(10-15*(i/26)+6*(i/26)**2)
   row=tab[j].copy();row['tick']=i;row['h']=h;row['n']=n
   for k in range(9):
    key=f'q{k}';row[key]=float(row[key])+(h-float(tab[j]['h']))*(float(tab[51][key])-float(tab[38][key]))
   F,B,alpha=get(26,n,i)
   z=np.load(p/f'H/{j}.npz')
   out.append(row);grid.append(g[j]);data.append((z['x'],z['b'],np.r_[F.ravel(),B.ravel(),(B+np.cross(z['center']-z['cg'],F)).sum(0)],alpha))
save(p/'N_plan.csv',out);np.save(p/'N_grid.npy',grid)
np.savez(p/'N_in.npz',ids=np.arange(len(out)),**dict(zip(('x','b','input','alpha'),map(np.array,zip(*data)))))

