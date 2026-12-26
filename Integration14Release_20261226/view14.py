from coord14 import P,rd,emit
import json,sys,numpy as np
data={}
ret={r['id']:r for r in rd('retain')}
for src in ['support','extra','hold','margin','timing']:
 with np.load(src+'.npz')as z:
  for r in rd(src):
   if r['tag'] not in 'none nom Aoff Boff Coff late early longFine tenPlay lag10 lag15 gap2 gap1'.split() and src!='timing':continue
   i=r['id'];x=z[i];p=x[:,[2,4]].max(1)
   y=ret[i]
   a=np.c_[x[:,0]/1000,p,x[:,3],x[:,16:23:3].sum(1),x[:,5],x[:,6]*1000,x[:,23]]
   ix=set(range(0,len(a),max(1,len(a)//430)))
   ix.update([0,len(a)-1,*np.argmax(a,axis=0),*np.argmin(a,axis=0)])
   for col,bound in [(1,79),(2,.1),(3,1),(5,50)]:
    for h in np.flatnonzero(np.diff(a[:,col]>bound)):ix.update([h,h+1])
   data.setdefault(r['case'],{})[r['tag']]=[y['flags'],y['first_loss_us'],round(float(y['velocity100_rad_s']),5),a[sorted(ix)].astype(float).round(4).tolist()]
p=P('Integration14.html')
s=P('screen14.txt').read_text(encoding='utf-8-sig').replace('__JSON__',json.dumps(data,separators=(',',':')))
if '--write'in sys.argv:p.write_bytes(s.encode('utf8'))
else:assert p.read_bytes()==s.encode('utf8')
print(len(data),sum(map(len,data.values())),p.stat().st_size)

