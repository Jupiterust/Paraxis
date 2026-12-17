import csv
from pathlib import Path
import numpy as np
def load(name):
    with open(name+'.csv',encoding='utf-8-sig') as f:
        return [{k:(float(t) if k!='mode' else t) for k,t in row.items()}for row in csv.DictReader(f)]
A=load('wall17');B=load('matched')
for row in A+B:
    if row['h']==.095 or row['mode']=='base':
        print('%d%d %3.1f %5.3f %2d %-7s'%(row['tail'],row['slot'],row['w'],row['h'],row['sign'],row['mode']),*(round(row[k],2)for k in ['wallMax','wallRMS','webRMS','rearRMS','pmax','compliance_um100']))
print(len(A),len(B))
print([max(row[k] for row in A+B)for k in ['forceErr','momentErr','energyErr','residual']])
print(max(abs(row['meshV']/row['cad']-1) for row in A+B))
assert (len(A),len(B))==(102,12)
paths=sorted(Path('.').glob('raw_*.npz')); assert len(paths)==12
for path in paths:
    _,tail,slot,sign,mode=path.stem.split('_')
    ref,=[r for r in A if (r['tail'],r['slot'],r['sign'],r['mode'],r['w'],r['h'])==(int(tail),int(slot),int(sign),mode,3,.095)]
    with np.load(path)as obj:
        X,t,F,U,R,V,vm,fix=(obj[k]for k in 'X t F U R V vm fix'.split())
    assert abs(F.sum(0)[2]-50*int(sign))<1e-9 and not U[fix].any() and not R[~fix].any()
    assert np.linalg.norm((F+R).sum(0))<1e-7 and np.linalg.norm(np.cross(X,F+R).sum(0))<1e-7
    x=X[t];u=U[t]
    mat=x[:,1:]-x[:,:1]
    volume=np.linalg.det(mat)/6.
    grad=np.linalg.solve(mat,u[:,1:]-u[:,:1])
    eps=.5*(grad+grad.transpose(0,2,1))
    D=eps-np.trace(eps,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
    stress=210000/1.30*np.sqrt(1.5*(D*D).sum((1,2)))
    assert np.max(abs(V-volume))<1e-10 and np.max(abs(stress-vm))<1e-7
    assert abs((F*U).sum()-ref['workHalf'])<1e-9
    print(path,round(vm.max(),3))
