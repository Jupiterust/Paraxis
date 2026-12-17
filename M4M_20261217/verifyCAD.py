from recheck import *
from scan import native,poses
from OCP.gp import gp_Trsf
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from scipy.spatial.transform import Rotation
z=data()
near={(r['scene'],r['a'],r['b'])for r in readcsv('near.csv')}
audit=[];aligned=[];closest=[]
for name,ms in poses().items():
 keys=list(ms);bounds=[]
 for k,T in ms.items():
  shape=g.tx(z[native(k)],T);b=Bnd_Box();BRepBndLib.AddOptimal_s(shape,b,False,True)
  bounds.append([b.CornerMin().Coord(),b.CornerMax().Coord()])
 b=np.array(bounds)
 h=(b[:,None,0]-b[None,:,1]).max(2);h=np.maximum(h,h.T)
 q=list(zip(*np.where(np.triu(h<=0,1))))
 missing=[(keys[i],keys[j]) for i,j in q if (name,keys[i],keys[j])not in near]
 print(name,len(q),len(missing),flush=True);assert not missing
 audit.append(dict(scene=name,pairs=len(keys)*(len(keys)-1)//2,overlapping_boxes=len(q),missed=len(missing)))
 for r in readcsv('fit_axes.csv'):
  if r['scene']!=name:continue
  a,b=r['a'],r['b'];A=z[a];B=z[native(b)];T=np.linalg.inv(ms[a])@ms[b]
  def find(v):return [(x,y)for rad,x,y in cyls(v) if abs(rad-float(r['R']))<1e-6]
  def score(pair):
   (x,u),(y,v)=pair
   return np.linalg.norm(np.cross((T@np.r_[y,1])[:3]-x,u))+np.linalg.norm(np.cross(T[:3,:3]@v,u))
  (x,u),(y,v)=min(((X,Y) for X in find(A) for Y in find(B)),key=score);y0=y
  y=(T@np.r_[y,1])[:3]
  R=Rotation.from_matrix(T[:3,:3]).as_matrix();v=R@v
  if v@u<0:v=-v
  W=Rotation.from_rotvec(np.cross(v,u)).as_matrix()
  p=x+u*((y-x)@u)
  mat=xf(W@R,p-W@R@y0)
  assert np.linalg.norm(p-y)<.0001
  value=common6(A,g.tx(B,mat))
  aligned.append(dict(scene=name,a=a,b=b,shift_mm=np.linalg.norm(p-y),rot_rad=np.linalg.norm(np.cross(v,u)),common_mm3=value))
dump('bounds',audit);dump('aligned',aligned);print(max(r['common_mm3']for r in aligned))

