from kit import *
import hashlib
d=Path('E:/Paraxis/M4LR6_20261216')
for n in ['L06M_E0.csv','L06M_E0.step']:
 assert hashlib.sha256((d/n).read_bytes()).hexdigest().upper()==next(x.split('  ')[0]for x in (d/'SHA256.txt').read_text().splitlines()if x.endswith('  '+n))
s=dict(zip([i['id']for i in readcsv(d/'L06M_E0.csv')],get(d/'L06M_E0.step'),strict=True))
out={}
for j in 'CD':
 for i in (2,3):
  q=j+str(i)
  # translation of E0 frame to B
  O=np.array([0,-125,0])
  r=np.array(precision(s['L'+j+'_b2'])[1:])-O;r=r/np.linalg.norm(r)
  n=np.array(precision(s['LH'+q+'pin'])[1:])-O;n/=np.linalg.norm(n)
  y=unit(n-r*(n@r));R=np.array([r,y,np.cross(r,y)]);T=xf(R,-R@O)
  out[q]=np.linalg.inv(T).tolist()
  v=g.tx(s['LA'+q],T)
  print(q,precision(v),R@n,flush=True)
  save(q,[v])
  pts=np.array(g.mesh(v)).reshape(-1,3);u=R@n
  for k in range(4): print(k,T[:3]@[*precision(s['LH'+q+'b'+str(k)])[1:],1],(T[:3]@[*precision(s['LH'+q+'b'+str(k)])[1:],1])@u,flush=True)
  rad=np.linalg.norm(np.cross(pts,u),axis=1)
  print(q,np.unique(np.round(pts[abs(rad-6)<.001]@u,2)),flush=True)
Path('mount.json').write_text(json.dumps(out))

