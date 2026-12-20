from pathlib import Path
s=Path("E:/Paraxis/M5F63_20261220/dyn/run63.py").read_text(encoding='utf-8-sig')
s=s.replace("np.load('grid.npy')","np.load(mode+'_grid.npy')").replace("rows('plan.csv')","rows(mode+'_plan.csv')")
exec(s[:s.index("if mode=='cal'")].replace(";sp=list(csv.reader(open('seeds.csv')))",""))
fn=fn.replace("if (mode.startswith('V') and it<1 and e61<1.0)","if (it<7)")
assert "if (it<7)" in fn
exec(fn)
given=dict(np.load(mode+'_in.npz'))

src=(root/'M5F60_20261220/exit/core60.py').read_text('utf-8-sig')
exec(src[src.index('def response'):src.index('def elastic58')].replace('s.required[2]-s.total','s.required[2]-s.rf'))
z=given
for j in given['ids'][batch::batches]:
 y=given['input'][j]
 print('TANGENT',j,flush=True)
 b55.stage44=mode;b55.setup(j);b55.storage44.clear()
 s=Dual(j,y[:135].reshape(45,3),y[135:270].reshape(45,3),y[270:])
 ans=response(s,given['x'][j],given['b'][j],j);os.chdir(project);b55.drop(j)
 np.save(f'T{j}.npy',ans)
