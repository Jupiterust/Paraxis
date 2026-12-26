"""Independent branch timing probe. R_miss, proxies in microseconds."""
import branch13 as b
from itertools import product
import sys
np=b.np
m,z,idx=b.restore('R_miss')
path=b.out/'corners.npz'; curves={}; rows=[]
def sim(code,times,dt):
 x,end=b.run_one(m,z,idx,times,dt)
 row,a=b.stats('R_miss',code,dt,times,x,end)
 rows.append(row);curves[row['id']]=a
for k,sgn in enumerate(product([-1,1],repeat=6)):
 # a 100us common reference shift keeps all uncertainty corners nonnegative
 times=[t+100*s for t,s in zip([100,100,100,4100,100,2100],sgn)]
 sim(f'corner{k:02d}',times,50)
sim('center',[100,100,100,4100,100,2100],50)
initial=rows[:]
for k in sorted({0,63,64,*[fn(range(64),key=lambda i:initial[i][key])for fn in (min,max) for key in ('peak_kPa','deficit_50ms_Ns','max_drop_mm')]}):
 row=initial[k];sim(row['mode'],[row[b_+'_loss_us']for b_ in b.boards],5)
print('cases',len(rows),'steps',sum(x['steps']for x in rows))
for row in rows[65:]:print(row['mode'],row['peak_kPa'],row['deficit_50ms_Ns'])
b.p.emit('corners',rows)
if '--write'in sys.argv:np.savez_compressed(path,**curves)
with np.load(path)as saved:
 assert list(curves)==saved.files and all(np.array_equal(saved[k],a)for k,a in curves.items())
