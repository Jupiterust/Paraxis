from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.GeomAbs import GeomAbs_Circle
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir
def edged(q,lo,hi):
 tool=BRepFilletAPI_MakeFillet(q)
 exp=TopExp_Explorer(q,TopAbs_EDGE)
 marks=set()
 while exp.More():
  e=TopoDS.Edge(exp.Current())
  cv=BRepAdaptor_Curve(e)
  if cv.GetType()==GeomAbs_Circle and abs(cv.Circle().Radius()-6.5)<1e-5:
   level=(np.array(cv.Circle().Location().Coord())-o)@a
   for m in [lo,hi]:
    if m not in marks and abs(level-m)<.0001:
     tool.Add(.18,e);marks.add(m)
  exp.Next()
 assert len(marks)==2
 tool.Build()
 assert tool.IsDone()
 return tool.Shape()
def cone(r,R,z,h):
 return BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0,0,z),gp_Dir(0,0,1)),r,R,h).Shape()
from kit import *
from pathlib import Path
import hashlib

d=Path('E:/Paraxis/M4LR7_20261217')
def loadold():
 lines=(d/'SHA256.txt').read_text().splitlines()
 for n in ['L07A_E0.step','L07A_E0.csv']:
  assert hashlib.sha256((d/n).read_bytes()).hexdigest().upper()==next(l.split('  ')[0]for l in lines if l.endswith('  '+n))
 return dict(zip([r['id']for r in readcsv(d/'L07A_E0.csv')],get(d/'L07A_E0.step'),strict=True))
def align(v):
 for j in ('2','3'):
  v['LAC'+j]=get('../arm/LNC'+j+'.step')[0]
  v['RAC'+j]=g.tx(v['LAC'+j],xf(np.eye(3),[0,250,0]))
def frame8(side,group):
 o=np.array([0,-125 if side=='L' else 125,0])
 a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
 u=np.array([0,1,0]);T=xf(np.column_stack((u,np.cross(a,u),a)),o)
 return o,a,T
def band(h,R=9.7):
 return simple(g.cut(g.ring(R+.6,R,h+.31,.75),g.block(0,-.65,h,15,1.30,2)))
if __name__=='__main__':
 v=loadold();align(v)
 new={};chk=[]
 for side in 'LR':
  for group in 'CD':
   key=side+group+'_';o,a,T=frame8(side,group)
   def ring(A,B,m,n):return g.tx(g.ring(A,B,m,n-m),T)
   h=80.58 if side=='L' else 80.05
   lo=h if side=='L' else h-.02
   # rebuild old shaft shoulder and groove from step
   q=simple(g.union(v[key+'monobloc'],ring(7.10,6.2,79.95,82.02)))
   q=simple(g.cut(q,ring(7.5,7,79.90,82.05)))
   if side=='R':q=simple(g.cut(q,ring(11.5,7,96.15,96.58)))
   sh=edged(g.cut(q,ring(7.1,6.5,lo,lo+1.39)),lo,lo+1.39)
   new[key+'monobloc']=sh
   new[key+'washer']=simple(g.cut(v[key+'washer'],ring(11,6.5,65.42,66))) if side=='L' else v[key+'washer']
   new[key+'thrust']=g.tx(band(h),T)
   half=g.cut(g.ring(10.,6.53,h,1.37),g.ring(10.5,9.7,h+.28,.81))
   half=g.cut(g.cut(half,cone(6.74,6.52,h-.02,.22)),cone(6.52,6.74,h+1.17,.22))
   for j,y in enumerate((.05,-10.05)):
    new[key+'half'+str(j+1)]=simple(g.tx(g.BRepAlgoAPI_Common(half,g.block(y,-11,80,10,22,3)).Shape(),T))
   print(key,'built',flush=True)
 save('J8',list(new.values()))
 new2=dict(zip(new,get('J8.step'),strict=True))
 rows=[]
 for k,q in new2.items():
  m,x,y,z=precision(q);dv=m-precision(new[k])[0];old=precision(v[k])[0]
  assert valid(q)[:2]==(1,True) and abs(dv)<.001
  rows.append(dict(id=k,V=m,delta=dv,g=m*.00785,x=x,y=y,z=z,old_g=old*.00785,net_g=(m-old)*.00785))
 out10('J8.csv',rows)
 print('mass',sum(x['net_g']for x in rows),flush=True)
 allq={**v,**new2}
 boxmap={k:np.array(g.box(q)).reshape(2,3) for k,q in allq.items()}
 rows=[];seen=set()
 for i,q in new2.items():
  for j,t in allq.items():
   if i==j or (j,i) in seen:continue
   a,b=boxmap[i],boxmap[j]
   if max(max(a[0]-b[1]),max(b[0]-a[1]))>0.6:continue
   seen.add((i,j))
   rows.append(dict(i=i,j=j,V=common6(q,t),gap=g.dist(q,t)))
 out10('touch8.csv',rows)
 print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
 assert max(x['V']for x in rows)<1e-5


