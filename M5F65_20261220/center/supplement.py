# Same full residual and convergence conditions as F64. Reuse LU while locally effective.
from pathlib import Path
src65=Path("run.py").read_text(encoding="utf-8-sig")
exec(src65[:src65.index("if mode!='QS':")])
from scipy.linalg import lu_factor,lu_solve
cache={}
jj=fn.index('  H=[')
kk=fn.index('  step=np.linalg.solve')
import textwrap
refresh65=fn[jj:kk]
fn65=fn[:jj]+'''  fresh=('factor' not in cache or abs(cache['at']-j)>10 or it>=7)
  if fresh:
'''+textwrap.indent(refresh65,' ')+'''   cache.update(at=j,factor=lu_factor(J))
  step=lu_solve(cache['factor'],-res)
  if it<7:
   alpha=1.
   if not fresh:
    X1=x+step[:482].reshape(2,241);B1=b+step[482:]
    H1,r1=s.fields(X1,B1)
    g1=np.array([loaded9.energy(J,X1[i],H1[i],1,False)[1]for i,J in enumerate(s.J)])
    if np.linalg.norm(np.r_[g1.ravel(),r1])>max(.95*err,2e-7):
     cache.clear();alpha=0.
   step*=alpha
  else:
'''+textwrap.indent(fn[fn.index('  best=(1e40'):fn.index('  x=x+step')],' ')+fn[fn.index('  x=x+step'):]
exec(fn65)
given=dict(np.load(project/f'{mode}_input.npz'))
targets=list(map(int,Path('windows.txt').read_text().split()))
order=list(dict.fromkeys([i for t in targets for i in range(max(0,t-2),min(len(sched),t+3))]))
if Path('extend.txt').is_file():
 order=list(dict.fromkeys(order+list(map(int,Path('extend.txt').read_text().split()))))
if mode.startswith('R'):order=given['ids'].tolist()
order=[j for j in range(515) if not (project/f'V{mode[1:]}/{j}.npz').exists()]
for j in order[batch::batches]:
 if (project/mode/f'{j}.npz').exists():continue
 rfgrid=normal65[j]
 try:
  with np.load(project/(f'V{mode[1:]}/{j}.npz'if mode.startswith('R')else f'QS/{j}.npz'))as v:solve(j,mode,v['x'],v['b'],*[given[h][j]for h in ('F','B','T')])
 except Exception:
  print('FAILED',j,flush=True);traceback.print_exc();os.chdir(project);b55.drop(j)

