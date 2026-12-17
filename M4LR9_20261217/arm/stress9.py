from pathlib import Path
import numpy as np,csv,sys
from scipy.linalg import eigvalsh
prev=Path('E:/Paraxis/M4LR8_20261217')
def rec(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def tbl(f,R):
 with open(f,'w',newline='',encoding='utf-8-sig') as o:
  w=csv.DictWriter(o,fieldnames=list(R[0]));w.writeheader();w.writerows(R)
def evalnp(f,ref,force):
 n=np.load(f);C,V,M=n['C'],n['V'],n['M'];E=eigvalsh(n['H'],np.load(ref)['H'])
 for tag,r in force.items():
  ff=np.array([[float(v[k])for k in ['Fx','Fy','Fz','Mx','My','Mz']]for v in r])
  assert ff.shape==(208,6),(tag,ff.shape)
  S=np.empty((len(C),len(r)))
  for k in range(0,len(r),16):
   a,b,c,d,e,g=(M@ff[k:k+16].T).transpose(1,0,2)
   S[:,k:k+16]=np.sqrt(.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*(d*d+e*e+g*g))
  i,j=np.unravel_index(S.argmax(),S.shape)
  s=S.max(axis=1);ix=s.argsort()
  ie=(C[:,1]<17).nonzero()[0];i2=ie[s[ie].argmax()]
  out=dict(model=Path(f).stem,tag=tag,n=len(V),dof=n['ndof'],V=V.sum(),res=n['res'],res2=n['res2'],e0=E.min(),e1=E.max(),peak=s.max(),eye=s[i2],ex=C[i2,0],ey=C[i2,1],ez=C[i2,2],mid=s[(C[:,1]>=17)&(C[:,1]<44)].max(),fork=s[C[:,1]>=44].max(),p99=s[ix[np.searchsorted(np.cumsum(V[ix]),.99*V.sum())]],x=C[i,0],y=C[i,1],z=C[i,2],motor=r[j]['motor'],ix=r[j]['ix'],mirror=r[j]['mirror'])
  print(Path(f).stem,tag,*np.round([s.max(),s[i2],out['mid'],out['fork'],out['p99'],*C[i]],3),flush=True)
  yield out
if __name__=='__main__':
 R=[]
 for arg in sys.argv[1:]:
  fname=prev/'eyesP.csv' if arg=='P' else Path(arg)
  data=rec(fname)
  force={t:[r for r in data if r['part']=='C2' and r['tag']==t] for t in dict.fromkeys(r['tag'] for r in data if r['part']=='C2')}
  for model,b in [('PC2',prev/'arm'),('QC2',Path('.'))]:
   for p in ['','eye','fine']:
    f=(Path('.') if p=='fine' else b)/(p+model+'_2.4.npz')
    if p=='fine' and model=='PC2':continue
    R.extend(evalnp(f,b/(model+'_2.4.npz'),force))
 tbl('stress9.csv',R)

