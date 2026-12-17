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
d=Path('E:/Paraxis/M4LR6_20261216')
def verify():
 lines=(d/'SHA256.txt').read_text().splitlines()
 for n in ['L06M_E0.step','L06M_E0.csv']:
  assert hashlib.sha256((d/n).read_bytes()).hexdigest().upper()==next(l.split('  ')[0]for l in lines if l.endswith('  '+n))
verify()
v=dict(zip([r['id']for r in readcsv(d/'L06M_E0.csv')],get(d/'L06M_E0.step'),strict=True))
new={}
chk=[]
for side in 'LR':
 o=np.array([0,-125 if side=='L' else 125,0])
 for group in 'CD':
  key=side+group+'_'
  a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
  u=np.array([0,1,0]);T=xf(np.column_stack((u,np.cross(a,u),a)),o)
  for j,t in [(2,89),(3,73)]:
   for k in (side+'A'+group+str(j),key+'b'+str(j)):
    m=np.array(g.mesh(v[k])).reshape(-1,3)-o
    s=m@a;r=np.linalg.norm(m-np.outer(s,a),axis=1)
    ix=(r<10.31)&(s>60)&(s<105)
    z=s[ix];chk.append(dict(id=k,low=z.min(),high=z.max(),radius=r[ix].min()))
    assert max(abs(z.min()-t+7),abs(z.max()-t-7))<.001
  def ring(A,B,m,n):return g.tx(g.ring(A,B,m,n-m),T)
  h=80.75 if side=='L' else 80.50
  lo=h if side=='L' else h-.02
  new[key+'monobloc']=edged(v[key+'monobloc'],lo,lo+1.22)
  cup=simple(g.union(g.ring(10.30,7.04,h-.45,.45),g.ring(10.30,9.63,h,1.16)))
  cup=g.cut(cup,cone(9.62,9.68,h+1.12,.06))
  new[key+'thrust']=g.tx(cup,T)
  half=g.ring(9.60,6.53,h,1.2)
  half=g.cut(g.cut(half,cone(6.74,6.52,h-.02,.22)),cone(6.52,6.74,h+1,.22))
  for j,y in enumerate((.05,-10.05)):
   new[key+'half'+str(j+1)]=simple(g.tx(g.BRepAlgoAPI_Common(half,g.block(-11,y,80,22,10,3)).Shape(),T))
  print(key,'built',flush=True)
out10('inputInitial.csv',chk)
save('J7initial',list(new.values()))
new2=dict(zip(new,get('J7initial.step'),strict=True))
rows=[]
for k,q in new2.items():
 m,x,y,z=precision(q);dv=m-precision(new[k])[0];old=precision(v[k])[0] if k in v else 0
 assert valid(q)[:2]==(1,True) and abs(dv)<.001
 rows.append(dict(id=k,V=m,delta=dv,g=m*.00785,x=x,y=y,z=z,old_g=old*.00785,net_g=(m-old)*.00785))
out10('J7initial.csv',rows)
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
out10('touch.csv',rows)
print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
assert max(x['V']for x in rows)<1e-5


