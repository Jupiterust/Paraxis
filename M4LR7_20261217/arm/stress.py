from pathlib import Path
import numpy as np, csv
from scipy.linalg import eigvalsh
from functools import lru_cache
def read(path):return list(csv.DictReader(Path(path).open(encoding='utf-8-sig')))
def save(path,rows):
 with open(path+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
@lru_cache(None)
def fe(q,h):return dict(np.load(f'{q}_{h}.npz'))
def diag():
 data=[];csv0=read('E:/Paraxis/M4LR6_20261216/L06M_E0.csv')
 for q in ['C2','C3','AC2','AC3','D2','D3']:
  s=next(float(r['V'])for r in (read('A_mass.csv')if q.startswith('A')else csv0)if (r.get('local')==q+'.step' or 'local'not in r and r['id']=='LA'+q))
  for h in ('3','2.4'):
   a=fe(q,h);H=a['H'];rel=eigvalsh(H,fe(q,'2.4')['H'])
   ratio=eigvalsh(H,fe(q[-2:],h)['H'])
   assert a['V'].min()>0
   data.append(dict(part=q,h=h,ndof=a['ndof'],tet=len(a['V']),Vcad=s,M_g=s*.0027,Vfe=a['V'].sum(),delta_pct=(a['V'].sum()/s-1)*100,Reye=a['res'],Rfixed=a['res2'],nodes_eye=a['eye']//3,nodes_fixed=a['fixed']//3,meshMin=rel.min(),meshMax=rel.max(),ratioMin=ratio.min(),ratioMax=ratio.max(),**dict(zip(['Fx','Fy','Fz','Mx','My','Mz'],np.diag(H)))))
 save('metrics',data)
def calc():
 rows=[];src=read('../eyes7.csv')
 for tag in dict.fromkeys(x['tag']for x in src):
  for q in ['C2','C3','D2','D3']:
   cases=[x for x in src if x['tag']==tag and x['part']==q]
   W=np.array([[float(x[k])for k in ('Fx','Fy','Fz','Mx','My','Mz')]for x in cases])
   assert len(W)==208
   h='3' if tag in ['coarse','old3']else '2.4'
   arm=q if q[0]=='D' or tag in ['original','old3'] or tag in ('C2','C3')and q!=tag else ('B' if tag.startswith('round')else 'A')+q
   for part in ([arm,'A'+q]if q[0]=='C'and tag in ['original','old3']else [arm]):
    a=fe(part,h);H=a['H'];V=a['V'];C=a['C']
    S=a['M']@W.T
    v=S[:,0]**2+S[:,1]**2+S[:,2]**2-S[:,0]*S[:,1]-S[:,1]*S[:,2]-S[:,0]*S[:,2]+3*(S[:,3]**2+S[:,4]**2+S[:,5]**2)
    del S
    vm=np.sqrt(np.maximum(v,0));del v
    s=vm.max(1);order=np.argsort(s);p=s[order[np.searchsorted(V[order].cumsum(),.99*V.sum())]]
    y=C[:,1]
    j,k=np.unravel_index(np.argmax(vm),vm.shape)
    rec=cases[k]
    U=W@H.T;work=np.sum(U*W,axis=1)
    assert work.min()>-1e-8
    rows.append(dict(tag=tag,arm=part,h=h,mode='coupled'if part==arm else 'same_load',peak=vm[j,k],p99Envelope=p,nearEye=s[y<17].max(),stem=s[(y>=17)&(y<44)].max(),upper=s[y>=44].max(),x=C[j,0],y=y[j],z=C[j,2],motor=rec['motor'],ix=rec['ix'],mirror=rec['mirror'],pose=rec['pose'],displacement=np.linalg.norm(U[:,:3],axis=1).max(),deg=np.rad2deg(np.linalg.norm(U[:,3:],axis=1)).max(),maxEnergy=.5*work.max(),**dict(zip(['Fx','Fy','Fz','Mx','My','Mz'],W[k]))))
 save('stress',rows)
if __name__=='__main__':diag();calc()


