from pathlib import Path
import csv
import numpy as np
from scipy.linalg import eigvalsh
d=Path('E:/Paraxis/M4LR7_20261217/arm')
def records(p):
 return list(csv.DictReader(Path(p).open(encoding='utf-8-sig')))
def write(p,rows):
 with open(p,'w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def solve():
 data=records('../eyes8.csv')+records('../eyesP.csv')
 out=[]
 for i in '23':
  h0=np.load(d/('AC'+i+'_2.4.npz'))['H']
  hn=np.load('NC'+i+'_2.4.npz')['H']
  for variant in ['A','N','P','locA','locN','locP']:
   k=variant+'C'+i
   p=(d if 'A' in variant else Path('.'))/(k+'_2.4.npz')
   if not p.is_file():continue
   fe=dict(np.load(p));H=fe['H'];C=fe['C'];V=fe['V'];M=fe['M']
   y=C[:,1];hmin,hmax=eigvalsh(H,h0)[[0,-1]];mesh=eigvalsh(H,np.load('PC'+i+'_2.4.npz')['H'] if 'P' in k else hn if 'N' in k else h0)
   print(k,mesh,hmin,hmax,flush=True)
   for tag in ['A7','AN','NN','NF','NS','PN','PF','PS','PE']:
    rr=[r for r in data if r['tag']==tag and r['part']=='C'+i]
    if not rr:continue
    W=np.array([[float(r[c])for c in ('Fx','Fy','Fz','Mx','My','Mz')]for r in rr]).T
    assert W.shape==(6,208)
    S=M@W;a,b,c,e,f,g=S.transpose(1,0,2)
    vm=np.sqrt(.5*((a-b)**2+(b-c)**2+(a-c)**2)+3*(e**2+f**2+g**2))
    v=vm.max(1);z=np.argsort(v);vc=V[z].cumsum()
    p99=v[z[np.searchsorted(vc,.99*V.sum())]]
    t,r=np.unravel_index(vm.argmax(),vm.shape)
    rec=rr[r];energy=(W*(H@W)).sum(0)/(W*(h0@W)).sum(0)
    out.append(dict(part=k,tag=tag,n=len(V),dof=fe['ndof'],volume=V.sum(),res=fe['res'],res2=fe['res2'],relmin=hmin,relmax=hmax,meshmin=mesh.min(),meshmax=mesh.max(),Wmin=energy.min(),Wmax=energy.max(),peak=v.max(),p99=p99,stem=v[(y>17)&(y<44)].max(),eye=v[y<=17].max(),upper=v[y>=44].max(),x=C[t,0],y=C[t,1],z=C[t,2],motor=rec['motor'],mirror=rec['mirror'],ix=rec['ix']))
    del a,b,c,e,f,g,S
 write('stress8.csv',out)
if __name__=='__main__':solve()


