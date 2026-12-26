"""Reapply the I08 mechanical subset incl. first right landing and recrossing."""
import numpy as np
from coord14 import rd,emit
out=[]
for src in ['support','extra','hold','margin','timing']:
 with np.load(src+'.npz')as z:
  for r in rd(src):
   i=r['id'];h=int(r['dt_us']);x=z[i];touch=x[:,3]>.1
   los=np.flatnonzero(touch[:-1]&~touch[1:])+1;arr=np.flatnonzero(touch)
   tail=x[-(100000//h):,7].max()
   flags=[x[:,[2,4]].max()>=79,x[:,1].min()<=0,len(los)>0,abs(x[:,5]).max()>=5,x[:,6].max()>=.05,tail>=.05,len(x)*h!=int(r['horizon_ms'])*1000]
   rs=[n for n,f in zip('pressure left right height angle speed short'.split(),flags)if f]
   out.append(dict(id=i,tag=r['tag'],window=len(x)*h,right_first_gt01_us=int(h*arr[0])if len(arr)else '',losses=len(los),first_loss_us=int(los[0]*h)if len(los)else '',velocity100_rad_s=float(tail),abs_z_mm=float(abs(x[:,5]).max()),right_end_N=float(x[-1,3]),left_min_N=float(x[:,1].min()),mechanical_only=int(not any(flags)),flags=' '.join(rs),valid=0,enable=0))
emit('retain',out)
for t in dict.fromkeys(r['tag']for r in out):
 rs=[r for r in out if r['tag']==t]
 if len(rs)==6:print(t,sum(r['mechanical_only']for r in rs),sum(r['losses']>0 for r in rs),round(max(r['velocity100_rad_s']for r in rs),5))


