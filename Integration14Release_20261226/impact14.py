from coord14 import rd,emit
import numpy as np
out=[]
for src in ['support','extra','hold','margin','timing']:
 with np.load(src+'.npz')as z:
  for r in rd(src):
   if r['tag']not in ('nom','early','late','hard','long','Aoff','Boff','Coff','fine')and int(r['horizon_ms'])<1000:continue
   x=z[r['id']].astype(float);t=x[:,0];f=x[:,16:23:3];u=x[:,15:23:3];dt=int(r['dt_us'])*1e-6
   idx=np.flatnonzero(f.sum(1)>1);a=x[:,3]>.1;off=np.flatnonzero(a[:-1]&~a[1:])+1
   b=np.flatnonzero((~a[:-1])&a[1:])+1
   peak=f.sum(1).argmax()
   i,j=np.unravel_index(f.argmax(),f.shape)
   z1=dict(id=r['id'],tag=r['tag'],status='OPEN',valid=0,enable=0)
   if len(idx):
    at=idx[0]
    z1.update(t1_us=int(t[at]),contact_speed_m_s=u[at,f[at].argmax()],peak_total_us=int(t[peak]),peak_total_N=f[peak].sum(),peak_local_id='ABC'[j],peak_local_N=f[i,j],peak_local_us=int(t[i]),first20ms_impulse_Ns=f[at:at+20000//int(r['dt_us'])].sum()*dt,work_in_J=(f*u).clip(min=0).sum()*dt,returned_J=(-(f*u)).clip(min=0).sum()*dt)
   z1.update(right_first_down_us='',right_next_up_us='',right_gap_in_first_loss_mm='',right_first_out_us='',right_start_N=x[0,3],right_peak_N=x[:,3].max(),right_end_N=x[-1,3],right_min_N=x[:,3].min(),right_positive_gap_max_mm=x[:,28].max(),right_first_under_pressure_kPa='')
   if len(off):
    k=off[0];l=next((a for a in b if a>k),len(x));g=np.flatnonzero(x[k:l,28]>0)
    z1.update(right_first_down_us=int(t[k]),right_next_up_us=int(t[l])if l<len(x)else '',right_gap_in_first_loss_mm=x[k:l,28].max(),right_first_out_us=int(t[k+g[0]])if len(g)else '',right_first_under_pressure_kPa=x[k,4])
   out.append(z1)
assert len(out[0])==max(map(len,out))
emit('impact',out)
print('Records',len(out))

