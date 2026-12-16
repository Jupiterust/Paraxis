from core10 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def plane(x,normal):
 return BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(*x),g.gp_Dir(*normal)),-150,150,-150,150).Face()
def com(v,w):
 a=g.BRepAlgoAPI_Common(v,w);assert a.IsDone();return a.Shape()
def props(face,indices):
 p=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(face,p,1e-9);A=p.Mass()
 if A<1e-10:return np.zeros((3,3))
 I=p.MatrixOfInertia();J=np.array([[I.Value(j+1,k+1)for k in range(3)]for j in range(3)])
 S=np.eye(3)*np.trace(J)/2-J
 a=np.array([1.,*np.array(p.CentreOfMass().Coord())[indices]])
 T=A*np.outer(a,a);T[1:,1:]+=S[np.ix_(indices,indices)]
 return T
angles=[6.3,7.9,8.6,9.6,10.2,10.29,10.31,11.5,13.1,17.1,21,23.1]
if __name__=='__main__':
 out={}
 fl=get(k8/'K08_key.step')[0]
 for i,v in enumerate(get('K09_arms.step')[:2],2):
  st=g.tx(v,np.linalg.inv(I6@frameM(ref,'L','C',i)@flat('C')))
  T=np.linalg.inv(flat('C'))@seat('C',i)
  disk=com(com(st,plane([0,55.5,0],[0,1,0])),g.tx(fl,T))
  plate=com(st,plane([0,62,0],[0,1,0]))
  heads=[com(plate,g.tx(bolt(3.75,p,7,9.2),T))for p in boltgroup()]
  def plan(s):return props(s,[0,2])
  base=plan(disk);hd=np.array([plan(p) for p in heads])
  print('joint',i,base,hd[:,0,0],flush=True)
  assert abs(base[0,0]-1034.154443)<1e-4 and max(abs(hd[:,0,0]-math.pi*(3.75**2-2.15**2)))<1e-5
  w=dict(face=base.tolist(),heads=hd.tolist(),T=T.tolist(),cuts=[])
  for x in angles:
   section=com(st,plane([x,0,0],[1,0,0]))
   seg=[]
   for face in g.walk(section,g.TopAbs_FACE):
    seg.append(dict(mat=props(face,[1,2]).tolist(),box=g.box(face)))
   window=g.block(-30,50,-30,30+x,15,60)
   A=plan(com(disk,window))
   B=[plan(com(p,window))[0].tolist() for p in heads]
   assert np.linalg.norm(A-base)<1e-5 if x>22 else True
   w['cuts'].append(dict(x=x,section=seg,disk=A.tolist(),heads=B))
  out[i]=w
 Path('sections.json').write_text(json.dumps(out))
