from stress import *
import sys
rows=[]
for src in (['../eyes7.csv']+sys.argv[1:]):
 cases=read(src)
 for tag in dict.fromkeys(r['tag']for r in cases):
  if src=='../eyes7.csv' and tag not in ('original','both','mu05','round','round05'):continue
  for i in ['2','3']:
   selected=[r for r in cases if r['tag']==tag and r['part']=='C'+i]
   W=np.array([[float(r[k])for k in ('Fx','Fy','Fz','Mx','My','Mz')]for r in selected])
   assert W.shape==(208,6)
   for variant in ['A','B','locA','locB']:
    part=variant+'C'+i
    if not Path(f'{part}_2.4.npz').is_file():continue
    d=fe(part,'2.4');C,V,M,H=d['C'],d['V'],d['M'],d['H']
    lam=eigvalsh(H,fe('C'+i,'2.4')['H'])
    a,b,c,e,f,h=(M@W.T).transpose(1,0,2)
    vm=np.sqrt(.5*((a-b)**2+(b-c)**2+(a-c)**2)+3*(e**2+f**2+h**2))
    del a,b,c,e,f,h
    j,t=np.unravel_index(vm.argmax(),vm.shape);rec=selected[t]
    s=vm.max(1);idx=np.argsort(s)
    def p(v):return s[idx[np.searchsorted(V[idx].cumsum(),v*V.sum())]]
    y=C[:,1];cr=np.hypot(C[:,0]-(.5*87.4+np.sqrt(.75)*17.05263158),C[:,1]-(np.sqrt(.75)*87.4-.5*17.05263158))
    rows.append(dict(file=src,tag=tag,part=part,n=V.size,ndof=d['ndof'],V=V.sum(),deltaH_min=lam.min(),deltaH_max=lam.max(),res=d['res'],res2=d['res2'],peak=s.max(),nearEye=s[y<17].max(),fork=s[y>=44].max(),corner=s[cr<3].max(),tetsNear=(cr<3).sum(),p99=p(.99),p999=p(.999),x=C[j,0],y=C[j,1],z=C[j,2],ix=rec['ix'],motor=rec['motor'],mirror=rec['mirror']))
save('pair',rows)


