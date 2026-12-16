from limits12 import c,tab
from prep11 import get,vol,g,valid
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
a=get(c/'head/Head11.step');s=get(c/'Shell11.step')[0]
print('raw mass decrease',.0014*(vol(a[1])-vol(s)),valid(s))
rows=[]
for label,v in [('solid',a[1]),('vent',s)]:
 for y in [-31.30,-15,-11.11,-11.09,-10.76,-10.74,-10.51,-10,-8,-5]:
  for z in [0.,2.59,2.61,5.59,5.61]:
   line=BRepBuilderAPI_MakeEdge(g.gp_Pnt(43,y,z),g.gp_Pnt(61,y,z)).Edge()
   w=g.BRepAlgoAPI_Common(v,line);assert w.IsDone()
   for e in g.walk(w.Shape(),g.TopAbs_EDGE):
    x,_,_,b,_,_=g.box(e)
    rows.append(dict(shape=label,y=y,z=z,start=x,end=b,radial=b-x))
tab('chord',rows)
for r in rows:
 if r['shape']=='vent' and (r['z']==0 or r['radial']<.61):print(*[round(r[k],4)for k in ['y','z','start','end','radial']])
