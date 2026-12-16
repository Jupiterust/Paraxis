from shell11 import *
from OCP.TopAbs import TopAbs_FACE
r=[]
for name,v in [('blank',get(k/'K09.step')[next(j for j,t in enumerate(readcsv(k/'K09_parts.csv')) if t['key']=='F1_0')]),('H',get('head/Head11.step')[15]),('L',get('head/Lock11.step')[15])]:
 if name=='blank':v=g.tx(v,np.linalg.inv(I6@at6(ref,'L','F1_0')))
 for j in range(6):
  p=move(j,BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(53,-41.1,0),g.gp_Dir(0,0,1)),-10,10,-10,10).Face())
  f=com(v,p)
  faces=list(g.walk(f,TopAbs_FACE))
  S=area(f)
  r.append(dict(name=name,j=j,area=S,n=len(faces),small=min(area(q)for q in faces),largest=max(area(q)for q in faces)))
  print(r[-1])
out10('plate.csv',r)
bad=[]
for q in readcsv(k/'shop/shellcheck.csv'):
 y=float(q['y']);rad=4.8 if y<=-10.5 else 5.2
 for a in q['angles'].split():
  b=float(a)*pi/180;x=53+rad*cos(b);z=abs(rad*sin(b))
  assert (46<x<53 and z<2.6 and -32.2<y<-11.1)or (53<x<61 and z<5.6 and -10.75<y<-4.55)
  bad.append([x,y,z])
print('old weak probe directions in cuts',len(bad))
