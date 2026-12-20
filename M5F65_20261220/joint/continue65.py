from pathlib import Path
s=Path('ladder.py').read_text('utf8')
s=s[:s.index("for j in given")].replace("load(mode+'_in.npz')","load('D_in.npz')").replace('if (it<7)','if (it<2)')
exec(s)
for j in given['ids'][batch::batches]:
 def previous(l):
  folder=project/(('D' if l<7 else 'E')+f'{l:02}')
  with np.load(folder/f'{j}.npz')as v:return v['x'],v['b']
 for l in range(7,17):
  label=f'E{l:02}';y=given['input'][j]*l/16
  x,b=[2*a-d for a,d in zip(previous(l-1),previous(l-2))]
  print('START',j,l,flush=True)
  try:solve(j,label,x,b,y[:135].reshape(45,3),y[135:270].reshape(45,3),y[270:])
  except Exception:
   traceback.print_exc();os.chdir(project);b55.drop(j);break
