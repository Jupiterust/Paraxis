from physics import *
p=base/'joint'
s=(p/'full.py').read_text().replace("mode+'_grid","'C'+'_grid").replace("mode+'_plan","'C'+'_plan")
s=s.replace('exec(fn)\ngiven=',"""fn=fn.replace('step=np.linalg.solve(J,-res);', '''step=np.linalg.solve(J,-res)
  if abs(step).max()>.015:
   for mu in [.001,.01,.1,1,10,100]:
    step=np.linalg.solve(J+np.diag(np.r_[np.full(482,mu),np.zeros(15)]),-res)
    if abs(step).max()<.012:break
   step*=min(1.,.014/abs(step).max())
  ''').replace('if (it<7)','if (it<18)')
exec(fn)
given=""")
(p/'regular.py').write_text(s)
(base/'regular.ps1').write_text((base/'full.ps1').read_text().replace('full.py','regular.py'))
z=dict(np.load(p/'C_in.npz'));z['ids']=[239,240,243,244,6,15,47]
for j in z['ids']:
 for key in ('x','b'):
  if j>200:z[key][j]=np.load(p/f'E09/{j}.npz')[key]
  elif j==47:z[key][j]=np.load('align/A/8.npz' if Path('align/A/8.npz').exists() else 'joint/C/221.npz')[key]
  else:z[key][j]=np.load(p/f'stat/{j+1}.npz')[key]
np.savez(p/'G_in.npz',**z)
