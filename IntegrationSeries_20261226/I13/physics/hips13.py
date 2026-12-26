"""Fine checks for the separate hips-only shock case at the high-pressure entries."""
import branch13 as b
import sys
np=b.np
rows=[];curves={}
for case in ('R_deep','F_black','R_black','F_deep'):
 m,z,index=b.restore(case);loss=dict(b.policies())['hips']
 x,end=b.run_one(m,z,index,loss,5)
 r,a=b.stats(case,'hips',5,loss,x,end)
 rows.append(r);curves[r['id']]=a
 print(r['id'],len(x),r['peak_kPa'],flush=True)
b.p.emit('hips5',rows)
f=b.out/'hips5.npz'
if '--write' in sys.argv:np.savez_compressed(f,**curves)
with np.load(f) as saved:assert saved.files==list(curves) and all(np.array_equal(saved[k],a) for k,a in curves.items())
print('OK',sum(map(len,curves.values())))
