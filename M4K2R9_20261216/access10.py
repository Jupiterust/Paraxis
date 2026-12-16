from merge10 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
from math import pi,cos,sin
def hexagon(af,lo,hi):
 w=BRepBuilderAPI_MakePolygon()
 for j in range(6):w.Add(g.gp_Pnt(53+af/3**.5*cos(j*pi/3),lo,af/3**.5*sin(j*pi/3)))
 w.Close()
 return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(),gp_Vec(0,hi-lo,0)).Shape()
def turn(j):
 c=cos(j*pi/3);s=sin(j*pi/3)
 return xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
p=parts8()
w=bolt(3.5,[53,0,0],-.08,25)
for z in [-2.58,2.58]:w=g.union(w,bolt(.5,[53,0,z],-1.38,1))
dr=hexagon(2.4,-65,-38)
s=get('thread/Set10.step')
a=local6()
ss=[*p[:2]]+[g.tx(item,turn(j)) for j in range(6)for item in s]
savepart(g.compound(ss+[a['M1_1']]),'service10.step')
def nearby(u,v):
 b,c=g.box(u),g.box(v)
 return all(max(b[j]-c[j+3],c[j]-b[j+3])<.005 for j in range(3))
rows=[]
for j in range(6):
 tool={'front':g.tx(w,turn(j)),'rear':g.tx(dr,turn(j)),'nut':ss[2*j+2],'screw':ss[2*j+3]}
 outer={'ring':ss[0],'PA':ss[1],'plate':a['M1_1'],'encoder':a['M1_3'],'wire':a['W1'],'flange':a['M1_0'],**{k:v for k,v in a.items() if k.startswith('F1_')}}
 for k,t0 in tool.items():
  for key,v in outer.items():
   d=common6(t0,v) if nearby(t0,v) else 0.
   rows.append(dict(i=j,tool=k,obstacle=key,volume=d))
   if d>1e-6:print(rows[-1],flush=True)
 for k,h in combinations(tool,2):
  rows.append(dict(i=j,tool=k,obstacle=h,volume=common6(tool[k],tool[h])))
out9x=out10
out9x('access.csv',rows)
print('access',len(rows),flush=True)
# Test two axial tool probes against input arms, each in motor coords.
rows=[]
for k,v in zip(arms,get('K09_arms.step')):
 m=str(mnum(k[1],int(k[-1])))
 arm=g.tx(v,np.linalg.inv(I6@at6(ref,'L','M'+m+'_0')))
 for j in range(6):
  t0=g.tx(w,turn(j))
  rows.append(dict(k=k,i=j,volume=common6(t0,arm) if nearby(t0,arm) else 0.))
out10('fronttool.csv',rows)
print([r for r in rows if r['volume']>1e-6])
