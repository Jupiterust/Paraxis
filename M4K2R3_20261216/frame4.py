from common4 import *
from fixed.fixed4 import local,point
def support():
 # direct backing at housing lugs; open sector for routing
 def c(r,x=0,z=0,l=-47.1,h=-44.1):return g.cyl(r,z,h-l,x,l,(0,1,0))
 a=g.cut(c(52.5),c(45,l=-48,h=-43))
 for deg in range(0,360,60):
  x,z=point(53,deg);a=g.union(a,c(5,x,z))
  for u,v in [(x,z),point(49,deg+9)]:a=g.cut(a,c(1.7,u,v,-48,-43))
 a=g.cut(a,c(5,*point(53,340),-48,-43))
 t=math.radians(20);co,si=math.cos(t),math.sin(t)
 a=g.cut(a,g.tx(g.block(39,-48,-4.2,24,6,8.4),xf(np.array([[co,0,-si],[0,1,0],[si,0,co]]))))
 assert valid(a)[:2]==(1,True);return a
if __name__=='__main__':
 a=support();print('single g',vol(a)*.0027,flush=True)
 w=g.STEPControl_Writer();assert int(w.Transfer(a,g.STEPControl_AsIs))==1 and int(w.Write('support.step'))==1
 b=g.read('support.step');print('error',vol(b)-vol(a),flush=True);assert abs(vol(b)-vol(a))<.01 and g.BRepCheck_Analyzer(b).IsValid()
 from overlay4 import overlay,matrices
 ts=dict(matrices());ass=overlay(True);rows=[]
 for i in range(1,5):
  m=g.tx(b,ts[i,'fixed']);x=g.box(m)
  for key,v in ass.items():
   y=g.box(v)
   if max(max(x[h]-y[h+3],y[h]-x[h+3]) for h in range(3))>.01:continue
   r=g.BRepAlgoAPI_Common(m,v);assert r.IsDone()
   rows.append(dict(m=i,key=key,V=sum(abs(vol(o)) for o in g.walk(r.Shape(),g.TopAbs_SOLID))))
  ass['plate'+str(i)]=m
 print('near',len(rows),'max',max(rows,key=lambda z:z['V']),flush=True);write4('support_pairs.csv',rows)
 print('wire clearance',g.dist(b,local()['WireEnvelope']),flush=True)

