from kit import *
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from armE import rx
Q=xf(rx(np.deg2rad(60.))@np.diag([1.,-1.,-1.]))
def examine(s):
 for e in g.walk(s,TopAbs_EDGE):
  e=TopoDS.Edge(e); c=BRepAdaptor_Curve(e)
  p=np.array([c.Value(k).Coord()for k in [c.FirstParameter(),c.LastParameter()]])
  if 82<p[:,0].mean()<91 and 15<p[:,1].mean()<20:yield e,p
if __name__=='__main__':
 q=g.tx(get('AC3.step')[0],np.linalg.inv(Q));print(np.linalg.inv(Q)@np.r_[58.74196115702483,66.46887750545491,-5.189412444074099,1])
 for k,(e,p) in enumerate(examine(q)):print(k,p.ravel())

