from physics import *
f61=root/'M5F61_20261220';prev=root/'M5F64_20261220';p=base/'joint'
p.mkdir(exist_ok=True)
if __name__=='__main__':
 a={r['uid']:r for sub in ('contact','mid')for r in rows(f61/sub/'map.csv')}
 g=np.load(root/'M5F35_20261219/guarded/grid.npz')
 kn={int(r['F61']):r['uid'] for r in rows(prev/'drive/safe_knots.csv')}
 ix=[r for r in rows(prev/'drive/safe_timing.csv') if r['W']=='2' or r['start']=='3360']
 data={};plan=[];grid=[];seed=[]
 for key in set(kn[int(r[k])]for r in ix for k in ('start','end')):
  t=a[key];q=np.array([float(t['q'+str(i)])for i in range(9)])
  path=f61/('contact' if key=='S14'else 'mid')/'static'/(t['tick']+'.npz')
  with np.load(path)as v:data[key]=(q,g[key][:720,5],v['x'],v['b'])
 for shift in (-3.5,0.):
  for r in ix:
   t=int(r['tick']);m=int(r['new']);lo,hi=[kn[int(r[k])]for k in ('start','end')]
   for j in range(m+int(hi in ('S16','S070'))):
    if shift==0 and j not in [0,m] and t+j not in [1733,4657]:continue
    u=j/m;h=u**3*(10-15*u+6*u*u)
    q,G,x,b=[(1-h)*v+h*w for v,w in zip(data[lo],data[hi])]
    q[[1,7]]+=shift+3.5
    plan.append(dict(tick=t+j,shift=shift,lo=lo,hi=hi,h=h,**{'q'+str(k):v for k,v in enumerate(q)}))
    grid.append(G);seed.append((x,b))
 save(p/'plan.csv',plan);np.save(p/'grid.npy',grid)
 np.savez(p/'stat_in.npz',input=np.zeros((len(plan),273)),x=np.array([v[0]for v in seed]),b=np.array([v[1]for v in seed]))
 (p/'run.py').write_bytes((prev/'joint/run.py').read_bytes())
 (base/'solve.ps1').write_bytes((prev/'solve.ps1').read_bytes())
 print(len(plan))
