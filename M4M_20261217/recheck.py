from link import *
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.TopAbs import TopAbs_IN
from OCP.gp import gp_Pnt
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
def cyls(q):
 for f in g.walk(q,g.TopAbs_FACE):
  x=BRepAdaptor_Surface(g.TopoDS.Face(f))
  if x.GetType()==GeomAbs_Cylinder:
   z=x.Cylinder()
   yield z.Radius(),np.array(z.Location().Coord()),np.array(z.Axis().Direction().Coord())
def check():
 f=data();m=json.loads(Path('poses.json').read_text());results=[];bores=[]
 def select(q,r):
  return [(x,y)for rad,x,y in cyls(q) if abs(rad-r)<1e-6]
 def bb(q):
  box=Bnd_Box();BRepBndLib.AddOptimal_s(q,box,False,False);return np.r_[box.CornerMin().Coord(),box.CornerMax().Coord()]
 def inside(q,p):return BRepClass3d_SolidClassifier(q,gp_Pnt(*p),1e-8).State()==TopAbs_IN
 def radius(q,p):
  pt=BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
  return min(BRepExtrema_DistShapeShape(pt,z).Value()for z in g.walk(q,g.TopAbs_FACE))
 for scene,t in scenes.items():
  for s in 'LR':
   for a,b,r in [(s+'D_monobloc',s+low(i),4)for i in [137,138]]+[(s+'A'+j+n,s+j+'_b'+n,9)for j in 'CD'for n in '23']:
    T=lambda k:np.array(m[scene]['T'][k]);c,d=select(f[a],r),select(f[b if b in f else b[1:]],r)
    def pt(k,p):return (T(k)@np.r_[p,1])[:3]
    def uv(k,p):return U(T(k)[:3,:3]@p)
    assert c and d,(a,b,len(c),len(d))
    err,ang=min((np.linalg.norm(np.cross(pt(a,x)-pt(b,y),uv(a,u))),np.linalg.norm(np.cross(uv(a,u),uv(b,v)))) for x,u in c for y,v in d)
    bores.append(dict(scene=scene,a=a,b=b,R=r,offset_mm=err,sin_angle=ang))
   if scene not in ('Q1_K012','Wheel_450'):continue
   for i,j in [(18,105),(18,110),(89,110)]:
    k='carrier' if i==89 else 'footplate'
    T=lambda z: g.matrix([0,0]+list(z[s+'.'+k]))
    M=np.linalg.inv(cp(t,s))@T(t)@np.linalg.inv(g.matrix([0,0]+list(base0['L.'+k])))@cp(base0,'L')
    a=g.tx(f[low(i)],M);b=f[low(j)]
    c=g.BRepAlgoAPI_Common(b,a);assert c.IsDone()
    solids=list(g.walk(c.Shape(),g.TopAbs_SOLID))
    total=sum(integral(v)[0]for v in solids)
    val=dict(scene=scene,side=s,i=i,j=j,common=total,n=len(solids),distance=g.dist(a,b) if not solids else 0)
    center='';depth='';box=''
    if solids:
     largest=max(solids,key=lambda q:integral(q)[0]); box=bb(c.Shape())
     bounds=bb(largest)
     rng=np.random.default_rng(17);p=(bounds[:3]+bounds[3:])/2
     probes=[p,np.array(integral(largest)[1:4]),*rng.uniform(bounds[:3],bounds[3:],(300,3))]
     good=[p for p in probes if inside(a,p) and inside(b,p)]
     assert good,(s,i,j)
     depth,center=max([(min(radius(a,p),radius(b,p)),p)for p in good[:4]],key=lambda x:x[0])
     center=' '.join('%.9f'%v for v in center);box=' '.join('%.6f'%v for v in box)
    results.append(dict(**val,inside_CPE=center,nearest_face_mm=depth,AABB_CPE=box))
    print(scene,s,i,j,total,depth,flush=True)
 dump('fit_axes',bores);dump('witness',results)
if __name__=='__main__':check()



