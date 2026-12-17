from form import *
from make4 import precision
from rib import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace,BRepPrimAPI_MakePrism,gp_Vec
C=Path('E:/Paraxis/M4LR3_20261216')
def sector(t,u,r,R,Y,Z):
 p=BRepBuilderAPI_MakePolygon();p.Add(g.gp_Pnt(0,Y,0))
 for h in np.linspace(t,u,8):p.Add(g.gp_Pnt(90*cos(radians(h)),Y,90*sin(radians(h))))
 p.Close()
 z=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(),gp_Vec(0,Z-Y,0)).Shape()
 return g.cut(g.BRepAlgoAPI_Common(z,bolt(R,[0,0,0],Y-1,Z+1)).Shape(),bolt(r,[0,0,0],Y-1,Z+1))
def update(j):
 src=C/'Dseat3.step' if j==3 else Path('E:/Paraxis/M4LR2_20261216')/'Hseat4.step'
 q=get(src)[0];k='L'+str(j);y=mid(k);sign=-A[k][1,1]
 # bridge four mounting holes into original arc by outer and inner returns
 z,Z=sorted([y+.9*sign,y+4.6*sign])
 for a,b in [(48,79),(202,221)]:
  v0=sector(a,b,47,54.6,z,Z)
  for a0 in np.deg2rad(np.arange(30,360,60)):
   x,_,v,_=A[k]@[50*cos(a0),0,50*sin(a0),1]
   v0=g.cut(v0,bolt(3.6,[x,0,v],y-9,y+9))
  q=g.union(q,v0)
 z,Z=sorted([y+5.45*sign,y+6.8*sign])
 q=g.union(q,sector(77,203,55,59.3,z,Z))
 return simple(q)
if __name__=='__main__':
 for j in (3,4):
  x=update(j);save('Vseat'+str(j),[x]);print(j,precision(x),flush=True)

