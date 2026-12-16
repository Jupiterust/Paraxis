from base7 import *
k7=k6.parent/'M4K2R6_20261216'
check(k7/'SHA256.txt','9D2F601F21193283507340A704C7AEC177B7902D6E3DE2D2F05045441EB75C75')
P=[53,0,0]
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def area(a):
 g1=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(a,g1,1e-8);return g1.Mass()
def py(y):return BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
def plane(v,s,y):return area(share(share(s,py(y)),share(v,py(y))))
if __name__=='__main__':
 b=readmotor()[1];print(g.box(b),vol(b))
 for j in range(6):
  z=share(b,g.tx(bolt(9,P,-38,-31),turn(j)))
  print(j,g.box(z),[(y,round(area(share(z,py(y))),4))for y in (-32.2,-32.8,-33.3,-33.8,-34.5,-35.1,-35.8,-36.2,-37.05)])
  a=share(b,g.tx(bolt(4.05,P,-34.3,-31.5),turn(j)))
  print('local ring',vol(a),pi*4.05**2*2.2,2*math.sqrt(4.05**2-vol(a)/pi/2.2))
