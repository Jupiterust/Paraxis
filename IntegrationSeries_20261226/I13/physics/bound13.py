import branch13 as b
import csv,sys
import numpy as np
p=b.out;case='R_miss'
m,z,idx=b.restore(case)
data=[];curves={}
for name in ['LRH','HRL']:
 for delay in ([2000] if name=='LRH' else [1750,1950,2000,2050,2250]):
  for dt in ([5,10,25] if delay==2000 else [5]):
   loss=[delay*name.index('L' if k=='R1' else 'R' if k=='R3' else 'H') for k in b.boards]
   x,end=b.run_one(m,z,idx,loss,dt)
   row,a=b.stats(case,name+'_'+str(delay),dt,loss,x,end)
   curves[row['id']]=a;data.append(row)
   print(row['id'],row['peak_kPa'],row['first_drop10_us'],flush=True)
b.p.emit('bound',data)
if '--write'in sys.argv:np.savez_compressed(p/'bound.npz',**curves)
with np.load(p/'bound.npz')as f:
 for k,x in curves.items():assert np.array_equal(f[k],x)

