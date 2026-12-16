from real import *
from functools import lru_cache
phase=[0,255,285,335,205]
def phi(j):return math.radians(60 if j=='C' else 65)
def pair(j):return [84,90.4] if j=='C' else [100.4,94]
def frameM(t,side,j,i):
 u=(place(t,j,i,side)[:3,:3]@rx(phi(j)))[:,0]
 n=rot(t,side+'.M1')[:,0]*(-1 if i==2 else 1)
 v=unit(n-u*(n@u));return xf(np.column_stack((u,v,np.cross(u,v))),frame(t,side)[0])
def frameS(t,side,j,i):return place(t,j,i,side)@xf(rx(phi(j))@np.diag([1.,-1.,-1.]))
def mnum(j,i):return (1 if j=='C' else 3)+(i-2)
def flat(j):
 a=np.radians(40 if j=='C' else 45);return xf(rx(-a))
def fork(x):
 rings=[]
 for l in (x,x+20):
  rings.append(g.union(ax(l-3,l+3,9),g.block(l-3,5,-6,6,11,12)))
 out=g.union(g.union(rings[0],g.block(x-3,12,-6,x+23-(x-3),6,12)),rings[1])
 return g.cut(out,ax(x-5,x+25,6))
def mkSlave(j,i):
 start=pair(j)[1]
 h=fork(start);Q=xf(rx(phi(j))@np.diag([1.,-1.,-1.]))
 tables=json.loads((P/'final_profile.json').read_text())
 tb=tables[name(j,i)[2:]]
 for row in tb[2:5]:row[3]-=1.5
 stem=g.cut(g.union(ax(82 if i==2 else 66,96 if i==2 else 80,12),loft(tb[:5])),ax(55,102,9))
 stem=g.tx(stem,np.linalg.inv(Q))
 # loft from the existing y' section toward the new fork bridge
 def seal(y,x,t,w):
  return g.TopoDS.Wire(g.tx(poly(y,x,t,w),np.linalg.inv(Q)))
 builder=BRepOffsetAPI_ThruSections(True,True,1e-7)
 builder.AddWire(poly(16,start+10,22,12))
 builder.AddWire(poly(22,86 if j=='C' else 90,16,13))
 builder.AddWire(seal(*tb[4]));builder.Build();assert builder.IsDone()
 return g.union(g.union(h,builder.Shape()),stem)
def mkMaster(j,i):
 x=pair(j)[0];h=fork(x)
 F=flat(j);z=56 if j=='C' else 69
 L=58 if j=='C' else 63
 # frame columns radial, motor-axis, tangential
 raw=g.union(ln(np.zeros(3),np.array([0.,1,0]),23,z,z+6),g.block(0,z,-8,L,6,16))
 raw=g.union(raw,ln(np.zeros(3),np.array([0.,1,0]),22,z-1.5 if j=='C' else z+5.99,z+.1 if j=='C' else z+7.5))
 raw=g.cut(raw,ln(np.zeros(3),np.array([0.,1,0]),6.6,z-4,z+10))
 T=frameM(ref,'L',j,i)@F
 U=np.linalg.inv(T)@ms(ref,'L',mnum(j,i),phase[mnum(j,i)])
 for deg in range(0,360,60):
  p=U@np.r_[16*np.cos(np.deg2rad(deg)),0,16*np.sin(np.deg2rad(deg)),1]
  raw=g.cut(raw,ln(np.r_[p[0],0,p[2]],np.array([0.,1,0]),1.65,z-5,z+10))
 # link section normal to v; plate section normal to radial
 raw=g.tx(raw,F)
 s=F[:3,:3].T@np.array([x+10,15,0])
 h=g.union(h,g.block(x+1,15,-5,18,4,10))
 a=np.radians(40 if j=='C' else 45)
 print('joint',j,i,s)
 # bridge from plate end to eye by loft
 def section(r,c,t,w):
  pp=BRepBuilderAPI_MakePolygon()
  for y,zz in [(-1,-1),(1,-1),(1,1),(-1,1)]:pp.Add(gp_Pnt(r,c+y*t/2,zz*w/2))
  pp.Close();return pp.Wire()
 B=BRepOffsetAPI_ThruSections(True,True,1e-7)
 B.AddWire(section(L-7,z+3,6,14));B.AddWire(section(L,z+3,6,14));B.AddWire(section(s[0],s[1],10,10));B.Build()
 r=g.union(g.union(raw,g.tx(B.Shape(),F)),h)
 if j=='D':r=g.cut(r,ax(60,x-3,11))
 return g.cut(r,ax(x-6,x+27,6))
def valid(v):return len(list(g.walk(v,g.TopAbs_SOLID))),g.BRepCheck_Analyzer(v).IsValid(),round(g.mass(v)*.0027,3)
if __name__=='__main__':
 for j in 'CD':
  for i in (2,3):
   print(j,i,valid(mkSlave(j,i)),valid(mkMaster(j,i)))


