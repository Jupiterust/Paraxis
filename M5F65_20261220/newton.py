from aligned import *
def prepare(folder,label,plan,grid,ids,init):
 save(folder/(label+'_plan.csv'),plan);np.save(folder/(label+'_grid.npy'),grid)
 np.savez(folder/(label+'_in.npz'),ids=ids,**init)
 code=(p/'sparse.py').read_text().replace("given=dict",'''fn=fn.replace("if (mode.startswith('V') and it<1)","if (it<7)")
assert "if (it<7)" in fn
exec(fn)
given=dict''')
 (folder/'full.py').write_text(code)
 (base/'full.ps1').write_text((base/'sparse.ps1').read_text().replace('sparse.py','full.py'))
if __name__=='__main__':
 a=rows(p/'B_plan.csv');g=np.load(p/'B_grid.npy')
 z=load(p/'B_in.npz');z.pop('ids')
 ids=[6,14,15,18,47,221]
 for n in [17,19]:
  t=load(q/f'L{n}_in.npz')
  for j in t['ids']:
   k=len(a);a.append(dict(list(rows(q/'plan.csv')[j].items())[:-1]));ids.append(k)
   for key in z:z[key]=np.concatenate([z[key],t[key][[j]]])
   g=np.concatenate([g,np.load(q/'grid.npy')[[j]]])
 prepare(p,'C',a,g,ids,z)
