from p8 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
from math import sin,cos,sqrt
k8=k7.parent/'M4K2R7_20261216'
k9=k7.parent/'M4K2R8_20261216'
check(k9/'SHA256.txt','A4F462E9C69D17393D5CB780D956AAC2484B726EB7F479E7B758A0683CDDA58B')
parts=get(k9/'shop/P9E.step')
plate=get(k8/'plate8.step')[0]
def hexagonal(af,lo,hi):
 poly=BRepBuilderAPI_MakePolygon()
 for i in range(6):
  a=i*pi/3
  poly.Add(g.gp_Pnt(53+af/sqrt(3)*cos(a),lo,af/sqrt(3)*sin(a)))
 poly.Close()
 return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(poly.Wire()).Face(),gp_Vec(0,hi-lo,0)).Shape()
def build():
 cap=g.union(bolt(3.68,P,-2.1,-.1),bolt(2.84,P,-4.5,-2.1))
 cap=cut(g.union(cap,bolt(2.5,P,-10.6,-4.5)),bolt(1.5,P,-10.7,.1))
 wrench=bolt(3.5,P,-.08,12)
 for z in [-2.58,2.58]:
  cap=cut(cap,bolt(.55,[53,0,z],-1.5,.1))
  wrench=g.union(wrench,bolt(.50,[53,0,z],-1.38,1))
 screw=cut(parts[3],hexagonal(2.5,-40,-37.9))
 left,right=export('Set10.step',[cap,screw])
 driver=hexagonal(2.4,-52,-38)
 print('baseline bboxes',g.box(parts[2]),g.box(parts[3]))
 print('new bboxes',g.box(left),g.box(right))
 results=[]
 for i in range(6):
  a,b,w,d=[g.tx(x,turn(i))for x in [left,right,wrench,driver]]
  obj=dict(front=parts[0],back=plate,pa=parts[1],nut=a,tie=b,tool=w,driver=d)
  for k,l in combinations(obj.keys(),2):
   if not {k,l}.intersection(['nut','tie','tool','driver']):continue
   delta=V(share(obj[k],obj[l]))
   assert delta<1e-6,(k,l,delta)
   results.append(dict(i=i,k=k,l=l,volume=delta))
  A=plane(a,parts[0],-2.1);B=plane(b,plate,-37.1)
  print('seat',i,A,B)
  assert abs(A-pi*(3.68**2-2.9**2))<1e-6
  assert abs(B-pi*(2.8**2-1.7**2))<1e-6
 tab('geom.csv',results)
 print('pairs',len(results),'masses',vol(left)*.00785,vol(right)*.00785,'deltaSix',6*.00785*(vol(left)+vol(right)-vol(parts[2])-vol(parts[3])))
build()
