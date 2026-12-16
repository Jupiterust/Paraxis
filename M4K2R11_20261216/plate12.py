from prep12 import *
from shell11 import move,com,area
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln,gp_Ax2,gp_Dir
from OCP.TopAbs import TopAbs_FACE
from itertools import combinations
def plate():
 o=next(i for i,q in enumerate(readcsv(k9/'K09_parts.csv')) if q['key']=='F1_0')
 return g.tx(get(k9/'K09.step')[o],np.linalg.inv(I6@at6(ref,'L','F1_0')))
def section(v,name):
 out=[]
 for j in range(6):
  p=move(j,BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(53,-41.1,0),g.gp_Dir(0,0,1)),-10,10,-10,10).Face())
  f=com(v,p);a=area(f)
  prop=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(f,prop,1e-8)
  x,y,z=prop.CentreOfMass().Coord();I=prop.MatrixOfInertia()
  cr=x*math.cos(j*math.pi/3)+z*math.sin(j*math.pi/3)
  t=np.array([math.cos(j*math.pi/3),0,math.sin(j*math.pi/3)])
  M=np.array([[I.Value(b+1,c+1) for c in range(3)] for b in range(3)])
  Ir=t@M@t;Iy=M[1,1];J=-t@M[:,1]
  sy0=g.box(f)[1];sy1=g.box(f)[4]
  out.append(dict(name=name,j=j,A=a,r=cr,y=y,Ir=Ir,Iy=Iy,J=J,W_approx=Ir/max(y-sy0,sy1-y),small=min(area(w)for w in g.walk(f,TopAbs_FACE))))
 return out
def near(a,b):
 u,v=g.box(a),g.box(b)
 return all(u[j]<v[j+3]+1e-5 and v[j]<u[j+3]+1e-5 for j in range(3))
if __name__=='__main__':
 u=read11('Head11')
 v=plate()
 A=section(v,'orig')+section(u[15],'H')
 pairs=[];gauges=[]
 ax=gp_Ax2(g.gp_Pnt(53,-44,0),gp_Dir(0,1,0))
 cone=BRepPrimAPI_MakeCone(ax,3.6,4.,1.9).Shape()
 # a through hole, on the outer side of the plate only
 boss=g.cut(cone,bolt(1.80,[53,0,0],-45,-41))
 w=u[15]
 for j in range(6):
  b=move(j,boss)
  print('land',j,common6(move(j,bolt(4.,[53,0,0],-42.1,-40.1)),v)-math.pi*32,flush=True)
  w=g.union(w,b);assert valid(w)[:2]==(1,True)
 for name,part in [('S',v),('R',w)]:
  u[15]=part
  y=savepart(g.compound(u),'K12'+name+'_local.step')
  assert len(y)==22 and all(valid(t)[:2]==(1,True)for t in y)
  print(name,'plate mass',vol(y[15])*.0027,'plate bounds',g.box(y[15]),flush=True)
  for i,j in combinations(range(22),2):
   near1=near(y[i],y[j]);hit=common6(y[i],y[j])if near1 else 0
   pairs.append(dict(name=name,i=i,j=j,near=int(near1),hit=hit))
  for j in range(6):
   gauge=move(j,bolt(1.6,[53,0,0],-65,-40.0))
   gauges.append(dict(name=name,j=j,headGap=g.dist(y[15],y[3+2*j]),toolgap=g.dist(gauge,y[15]),toolhit=common6(gauge,y[15])))
  if name=='R':A+=section(y[15],'R')
 out10('plate12.csv',A);out10('pairs12.csv',pairs);out10('tool12.csv',gauges)
 print(A[::6],gauges[::6],max(q['hit'] for q in pairs))

