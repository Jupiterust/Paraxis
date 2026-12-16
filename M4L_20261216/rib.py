from makeL import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
def rib(k):
 y=mid(k);sign=-A[k][1,1]
 q=fixture(k)
 p=BRepBuilderAPI_MakePolygon()
 y1=min(y+.8*sign,y+5.5*sign);y2=max(y+.8*sign,y+5.5*sign)
 for b in [None,76,136,204]:
  p.Add(g.gp_Pnt(0 if b is None else 105*cos(radians(b)),y1,0 if b is None else 105*sin(radians(b))))
 p.Close()
 s=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(),gp_Vec(0,y2-y1,0)).Shape()
 s=g.BRepAlgoAPI_Common(s,bolt(59.5,[0,0,0],y1-1,y2+1)).Shape()
 s=g.cut(s,bolt(46.2,[0,0,0],y1-1,y2+1))
 for b in angles:s=g.union(s,box(b,50,y1,-11,10.99,y2-y1,22))
 for a in np.deg2rad(np.arange(30,360,60)):
  x,_,z,_=A[k]@[50*cos(a),0,50*sin(a),1]
  s=g.cut(s,bolt(3.6,[x,0,z],y1-1,y2+1))
 q=g.union(q,s)
 from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
 w=ShapeUpgrade_UnifySameDomain(q,True,True,False);w.Build();q=w.Shape()
 assert valid(q)[:2]==(1,True)
 return q
if __name__=='__main__':
 d={'seat'+k:rib(k)for k in A}
 for b in angles:d['rail'+str(b)]=rail(b)
 save('L01B_frame',list(d.values()))
 rows=[]
 for k,v in d.items():
  m,x,y,z=props(v);rows.append(dict(id=k,grams=m,x=x,y=y,z=z))
 out10('frameB.csv',rows)
 print('B',sum(q['grams']for q in rows)-109.875284)
 for j in '1234':save('Bseat'+j,[d['seatL'+j]])
