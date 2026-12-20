from newton import *
z=load(p/'C_in.npz');z.pop('ids')
ids=[239,240,243,244]
np.savez(p/'D_in.npz',**z,ids=ids)
code=(p/'full.py').read_text('utf-8-sig')
code=code[:code.index("for j in given")] + """
for j in given['ids'][batch::batches]:
 x=given['x'][j];b=given['b'][j]
 for l in range(1,17):
  label=f'D{l:02}';y=given['input'][j]*l/16
  print('START',j,l,flush=True)
  try:
   solve(j,label,x,b,y[:135].reshape(45,3),y[135:270].reshape(45,3),y[270:])
   with np.load(project/label/f'{j}.npz')as d:x=d['x'];b=d['b']
  except Exception:
   traceback.print_exc();os.chdir(project);b55.drop(j);break
"""
code=code.replace("mode+'_grid","'C'+'_grid").replace("mode+'_plan","'C'+'_plan")
(p/'ladder.py').write_text(code)
(base/'ladder.ps1').write_text((base/'full.ps1').read_text().replace('full.py','ladder.py'))


