from pathlib import Path
s=Path("E:/Paraxis/M5F63_20261220/dyn/run63.py").read_text(encoding='utf-8-sig')
s=s.replace("np.load('grid.npy')","np.load('C'+'_grid.npy')").replace("rows('plan.csv')","rows('C'+'_plan.csv')")
exec(s[:s.index("if mode=='cal'")].replace(";sp=list(csv.reader(open('seeds.csv')))",""))
fn=fn.replace("if (mode.startswith('V') and it<1 and e61<1.0)","if (it<7)")
assert "if (it<7)" in fn
fn=fn.replace('step=np.linalg.solve(J,-res);', '''step=np.linalg.solve(J,-res)
  if abs(step).max()>.015:
   for mu in [.001,.01,.1,1,10,100]:
    step=np.linalg.solve(J+np.diag(np.r_[np.full(482,mu),np.zeros(15)]),-res)
    if abs(step).max()<.012:break
   step*=min(1.,.014/abs(step).max())
  ''').replace('if (it<7)','if (it<18)')
exec(fn)
given=dict(np.load(mode+'_in.npz'))
for j in given['ids'][batch::batches]:
 if (project/mode/f'{j}.npz').exists():continue
 y=given['input'][j];print('START',j,flush=True)
 try:
  solve(j,mode,given['x'][j],given['b'][j],y[:135].reshape(45,3),y[135:270].reshape(45,3),y[270:])
 except Exception:
  print('FAILED',j,flush=True);traceback.print_exc();os.chdir(project);b55.drop(j)

