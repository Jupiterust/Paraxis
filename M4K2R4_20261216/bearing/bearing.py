from source import *
from faces import dims
path=Path('E:/Paraxis/M4K2R2_20261216/flange.csv')
assert g.file(path)=='EB949ADAD8309B5A5E2F828CC38CB0E4595B7F50BC1C6AE6FCF31CFC05315B94'
out=[]
e=np.array([0.,1.,0.])
for v in csv.DictReader(path.open(encoding='utf-8-sig')):
 F=np.array([float(v['F'+k]) for k in 'xyz'])
 M=np.array([float(v['M'+k]) for k in 'xyz'])*1000
 F[1]=M[1]=0
 R2=(np.cross(e,M)-3*F)/18
 R1=F-R2
 err=max(np.linalg.norm(np.cross(e,-3*R1-21*R2)-M),np.linalg.norm(R1+R2-F))
 assert err<1e-8
 out.append(dict(**v,R1x=R1[0],R1z=R1[2],R2x=R2[0],R2z=R2[2],R1=np.linalg.norm(R1),R2=np.linalg.norm(R2),newM=np.linalg.norm(M-np.cross(e,F))/1000,err=err))
rows('loads.csv',out)
for w in [out[:768],out[768:],out]:
 for k in ('R1','R2','axial','newM','err'):
  r=max(w,key=lambda x:float(x[k]));print(k,r[k],r['i'],r['m'],r['share'],flush=True)
rows('simple_cyl.csv',list(dims(step(b))))
rows('cnc.csv',[dict(name=f.name,**s) for f in (p/'cnc').glob('*.STEP') for s in info(step(f))])
