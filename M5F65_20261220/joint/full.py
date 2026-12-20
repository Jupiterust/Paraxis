from pathlib import Path
s=Path("E:/Paraxis/M5F63_20261220/dyn/run63.py").read_text(encoding='utf-8-sig')
s=s.replace("np.load('grid.npy')","np.load(mode+'_grid.npy')").replace("rows('plan.csv')","rows(mode+'_plan.csv')")
exec(s[:s.index("if mode=='cal'")].replace(";sp=list(csv.reader(open('seeds.csv')))",""))
fn=fn.replace("if (mode.startswith('V') and it<1 and e61<1.0)","if (it<7)")
assert "if (it<7)" in fn
exec(fn)
given=dict(np.load(mode+'_in.npz'))
for j in given['ids'][batch::batches]:
 if (project/mode/f'{j}.npz').exists():continue
 y=given['input'][j];print('START',j,flush=True)
 try:
  solve(j,mode,given['x'][j],given['b'][j],y[:135].reshape(45,3),y[135:270].reshape(45,3),y[270:])
 except Exception:
  print('FAILED',j,flush=True);traceback.print_exc();os.chdir(project);b55.drop(j)

