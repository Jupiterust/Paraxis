from common7 import *
# local construction audit in original topology and solid classification
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepAdaptor import BRepAdaptor_Surface
a=readmotor()[2];r=get('light/P7A.step')[0]
mask=bolt(36,[0,0,0],-4.5,1)
for i in range(6):
 c=math.cos(i*math.pi/3);s=math.sin(i*math.pi/3)
 T=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
 mask=g.union(mask,g.tx(g.block(32,-4.5,-11,29,6,22),T))
 mask=g.union(mask,g.tx(g.block(33,-7.5,-1 if not i%2 else -17.5,13,8,18.5),T))
 mask=g.cut(mask,g.tx(bolt(3.5,[53,0,0],-2.1,1),T))
z=g.BRepAlgoAPI_Common(a,mask);assert z.IsDone()
obj=z.Shape()
print('direct',valid(obj),vol(obj),vol(r),vol(obj)-vol(r),flush=True)
assert valid(obj)[:2]==(1,True)
for k,ref,v in [('original',a,r),('clipped',obj,r),('readback',r,obj)]:
 b=BRepClass3d_SolidClassifier(ref);n=e=0
 for face in g.walk(v,g.TopAbs_FACE):
  for vertex in g.walk(face,g.TopAbs_VERTEX):
   point=g.BRep_Tool.Pnt_s(g.TopoDS.Vertex(vertex));b.Perform(point,.0001);n+=1
   if b.State() not in [g.TopAbs_IN,g.TopAbs_ON]:e+=1
 print(k,n,e,flush=True)

