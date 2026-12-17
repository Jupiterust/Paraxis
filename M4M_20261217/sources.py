from baseL import *
from pathlib import Path
import json,csv
root=Path('E:/Paraxis')
up=root/'M4LR18_20261217/L18C_E0'
lo=root/'M4K2_20261216/K02E_II_L_080.step'
nums=[126,127,128]+[i for i in range(148) if i not in (126,127,128,139)]+[158]
def low(k):return 'low%03d'%k
def data():
 a=dict(zip([r['id']for r in readcsv(str(up)+'.csv')],get(str(up)+'.step'),strict=True))
 q=get(str(lo));print(len(a),len(q),flush=True)
 assert len(q)==164 and len(a)==505
 a.update(dict(zip(map(low,nums),q[16:],strict=True)))
 return a
def integral(v):
 p=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(v,p,1e-9)
 m=p.MatrixOfInertia();return [p.Mass(),*p.CentreOfMass().Coord()]+[m.Value(i+1,j+1)/p.Mass() for i in range(3)for j in range(3)]
def dump(f,a):
 with open(f+'.csv','w',newline='',encoding='utf-8-sig')as w:
  x=csv.DictWriter(w,list(a[0]));x.writeheader();x.writerows(a)
if __name__=='__main__':
 a=data()
 ids=['V','x','y','z']+['i'+i+j for i in 'xyz'for j in 'xyz']
 dump('integrals',[dict(id=k,**dict(zip(ids,integral(q))))for k,q in a.items()])
 print('done',flush=True)
 np.savez_compressed('meshes.npz',**{k:np.array(g.mesh(q)).reshape(-1,3)for k,q in a.items()})

