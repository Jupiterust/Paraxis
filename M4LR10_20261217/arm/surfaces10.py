from kit import *
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopoDS import TopoDS
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.TopAbs import TopAbs_FACE
a=get("RC2.step")[0];rows=[]
for face in g.walk(a,TopAbs_FACE):
 s=BRepAdaptor_Surface(TopoDS.Face(face))
 if s.GetType()!=GeomAbs_Cylinder:continue
 c=s.Cylinder();d=np.array(c.Axis().Direction().Coord());p=np.array(c.Location().Coord());p-=d*(p@d)
 rows.append(dict(r=c.Radius(),x=p[0],y=p[1],z=p[2],dx=d[0],dy=d[1],dz=d[2],span=s.LastVParameter()-s.FirstVParameter(),angle=s.LastUParameter()-s.FirstUParameter()))
out10('surfaces.csv',rows)
assert any(abs(row['r']-3.5)<1e-7 and abs(row['x']-78.5)<1e-7 and abs(row['y']-12.30)<1e-7 for row in rows)
assert any(abs(row['r']-9)<1e-7 and abs(row['span']-14)<1e-7 and abs(abs(row['dx'])-1)<1e-7 for row in rows)
assert sum(abs(row['r']-6)<1e-7 for row in rows)>=2 and any(abs(row['r']-4)<1e-7 for row in rows)

