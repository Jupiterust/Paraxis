from physics import *
p=base/'joint'
src=(p/'full.py').read_text()
if __name__=='__main__':
 data=[];gr=[];plan=[]
 for name,j in [('I',239),('I',240),('I',243),('I',244)]:
  for k in range(5):
   a='I' if k==2 else 'J';i=j if k==2 else 4*[239,240,243,244].index(j)+k-(k>2)
   u='C'if a=='I'else a
   v=np.load(p/f'{a}/{i}.npz');y=np.load(p/f'{a}_in.npz')['input'][i]
   plan.append(rows(p/f'{u}_plan.csv')[i]);gr.append(np.load(p/f'{u}_grid.npy')[i])
   data.append((v['x'],v['b'],y,v['center'],v['R']))
 save(p/'T_plan.csv',plan);np.save(p/'T_grid.npy',gr)
 np.savez(p/'T_in.npz',ids=[i for i in range(20) if i%5 in [1,2,3]],**dict(zip(['x','b','input','center','R'],map(np.array,zip(*data)))))
 (p/'tan.py').write_text(src[:src.index("for j in given")]+"""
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
""")
 (base/'tan.ps1').write_text((base/'full.ps1').read_text().replace('full.py','tan.py').replace('Get-ChildItem $v -Filter *.npz','Get-ChildItem -Filter T*.npy'))
