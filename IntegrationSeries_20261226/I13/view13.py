import csv,sys,json
import numpy as np
from pathlib import Path as P
D=[]
for tab,arc in [('summary','traces'),('hips5','hips5'),('bound','bound'),('corners','corners'),('split','split')]:
 with np.load('physics/'+arc+'.npz')as z:
  for r in csv.DictReader(open('physics/'+tab+'.csv',encoding='utf-8-sig')):
   x=z[r['id']];dt=int(r['dt_us'])
   idx=np.unique(np.r_[np.linspace(0,len(x)-1,240,dtype=int),np.argmax(x[:,[1,3,6,8]],axis=0),np.argmin(x[:,0]+x[:,2])])
   data=np.column_stack([idx*dt/1000,x[idx,1],x[idx,3],x[idx,6],x[idx,0],x[idx,2]])
   D.append(dict(id=r['id'],k=r['case'],m=r['mode'],step=dt,stop=int(r['stop_us'])//1000,w=round(float(r['weight_N']),3),peak=round(float(r['peak_kPa']),4),t=r['first_79_us'],d=r['first_drop10_us'],times={k[:-8]:int(v)for k,v in r.items()if k.endswith('_loss_us')and v},data=data.round(4).tolist()))
s=P('screen13.txt').read_text(encoding='utf-8-sig').replace('/*TRACES*/',json.dumps(D,separators=(',',':')))
if '--write'in sys.argv:P('Integration13.html').write_bytes(s.encode())
else:assert P('Integration13.html').read_bytes()==s.encode()
print(len(D),len(s))
