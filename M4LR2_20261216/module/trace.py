"""E0 STEP 370 solids. Units mm. Independent of plate/load model."""
from pathlib import Path
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
from OCP.gp import gp_Trsf
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
import hashlib,csv,json,math,numpy as np
home=Path(__file__).resolve().parent
l=Path('E:/Paraxis/M4L_20261216')
def sha(path):return hashlib.sha256((l/path).read_bytes()).hexdigest().upper()
for name,path in [('11CDCA98B86126F98AFE1A6EED815894D3BE50CE258DDA7F24BE16E4211C8B4E','L01B_E0.step'),('C2C5A46C166BBC1BD9B70686DF01421AF0ABF64DD2C8C28A31C2A92FE991A51B','assemblyB.csv'),('A131D94D9C671F4953A095573F713EF2D6956BC4DFA12A6CDA55A3F73B85DD8D','motors.json')]:
 assert sha(path)==name
def save(name,rows):
 with open(home/(name+'.csv'),'w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def rows(name):return list(csv.DictReader((home/(name+'.csv')).open(encoding='utf-8-sig')))
def rot(deg):
 t=math.radians(deg);c=math.cos(t);s=math.sin(t)
 return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def bbox(v,deg=0):
 t=gp_Trsf();t.SetValues(*np.c_[rot(deg),np.zeros(3)].ravel())
 v=BRepBuilderAPI_Transform(v,t,False).Shape()
 b=Bnd_Box();BRepBndLib.AddOptimal_s(v,b,False,False)
 return np.array([*b.CornerMin().Coord(),*b.CornerMax().Coord()]).reshape(2,3)
def half(k):return k[4] if k.startswith('seat') else k[0]
def read():
 r=STEPControl_Reader();assert int(r.ReadFile(str(l/'L01B_E0.step')))==1 and r.TransferRoots()
 v=r.OneShape();e=TopExp_Explorer(v,TopAbs_SOLID);out={}
 for row in csv.DictReader((l/'assemblyB.csv').open(encoding='utf-8-sig')):
  assert e.More();out[row['id']]=e.Current();e.Next()
 assert not e.More() and len(out)==370
 return out
T={k:np.array(v)for k,v in json.loads((l/'motors.json').read_bytes()).items()}
mids={k:float((v@[0,-41.1,0,1])[1])for k,v in T.items()}
if __name__=='__main__':
 parts=read();print('E0',len(parts),flush=True)
 data=[]
 for n,v in parts.items():
  for b in [0,110,170]:
   a=bbox(v,b)
   data.append(dict(id=n,deg=b,**dict(zip('n0 y0 t0 n1 y1 t1'.split(),a.ravel()))))
  if n.startswith('rail'):print(data[-2:],flush=True)
 save('bounds',data)

