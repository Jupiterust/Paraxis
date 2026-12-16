from common8 import *
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopoDS import TopoDS
k8=k7.parent/'M4K2R7_20261216'
here9=Path(__file__).resolve().parent
def out9(k,r):
 with (here9/k).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def edges(s):
 for v in g.walk(s,g.TopAbs_EDGE):
  v=TopoDS.Edge(v);c=BRepAdaptor_Curve(v)
  pts=np.array([c.Value(x).Coord() for x in [c.FirstParameter(),c.LastParameter()]])
  yield v,pts
if __name__=='__main__':
 check(k8/'SHA256.txt','844B712CA0AA3823380707EB5B7474ABF4C9A788B39DCFB6314398D36BDE0AEC')
 assert h6(k8/'K08_review.zip')=='373E09B3E1C1EB8A5CB52381F513F7B610AD7AA7EF3B93BAF3FF539EAC19C06D'
 inputs=json.loads((k8/'sources.json').read_bytes())
 for p,v in inputs.items():assert h6(Path(p))==v[1]
 Path('sources.json').write_bytes((k8/'sources.json').read_bytes())
 print('source checked',len(inputs))
 a=get(k8/'K08_arms.step')
 for i in (2,3):
  b=g.tx(a[i-2],np.linalg.inv(I6@frameM(ref,'L','C',i)@flat('C')))
  for v,pts in edges(b):
   if pts[:,1].min()<61.999 or not(7<pts[:,0].mean()<11.6):continue
   print(i,np.round(pts.flatten(),3))
  print(g.box(b))


