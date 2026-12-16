from source import *
def dims(A):
 for i,v in enumerate(A):
  for j,f in enumerate(g.walk(v,g.TopAbs_FACE)):
   ad=g.BRepAdaptor_Surface(g.TopoDS.Face(f));t=ad.GetType()
   if t!=g.GeomAbs_Cylinder:continue
   cy=ad.Cylinder();u=np.array(cy.Axis().Direction().Coord())
   if abs(u[1])<.999:continue
   x,y,z=cy.Location().Coord();bb=g.box(f)
   yield dict(i=i,j=j,d=round(cy.Radius()*2,6),x=round(x,6),z=round(z,6),pcd=round(2*np.hypot(x,z),6),theta=round(np.degrees(np.arctan2(z,x))%360,6),lo=bb[1],hi=bb[4],span=round(np.degrees(ad.LastUParameter()-ad.FirstUParameter()),6))
if __name__=='__main__':
 A=step(a);t=list(dims(A));rows('cyl.csv',t)
 for k in [0,1,2,3,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,58,59,60,61,62,95,107,137]:
  print(k,[(r['d'],r['pcd'],r['theta'],r['lo'],r['hi']) for r in t if r['i']==k and (r['pcd']<.0001 or (r['theta']<65 and r['span']>200))][:12])
 bb=info(A)
 data=[]
 for i in [41,45,62,52,44,51,58,42,1,127]:
  for j in [0,1,3,41,42,44,45,46,47,48,49,51,52,53,58,59,60,61,62,95,127,137]:
   if i==j:continue
   if bb[i]['y0']>bb[j]['y1'] or bb[i]['y1']<bb[j]['y0']:continue
   gap=g.dist(A[i],A[j])
   if gap>1.2:continue
   z=g.BRepAlgoAPI_Common(A[i],A[j]);assert z.IsDone()
   data.append(dict(i=i,j=j,gap=gap,common=sum(abs(g.mass(q)) for q in g.walk(z.Shape(),g.TopAbs_SOLID))))
   rows('contact.csv',data)

