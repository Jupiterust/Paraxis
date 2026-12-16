from datum import *
from math import pi
check(d5/'SHA256.txt','C2A70D675AFD107D588B6E9332319A6EB6AAE946BD093671DAE645608246FE5A')
def cut(s,t):
 m=g.BRepAlgoAPI_Cut(s,t);assert m.IsDone()
 return m.Shape()
def share(s,t):
 m=g.BRepAlgoAPI_Common(s,t);assert m.IsDone()
 return m.Shape()
def V(s):return sum(abs(vol(w)) for w in g.walk(s,g.TopAbs_SOLID))
def export(name,parts):
 w=g.STEPControl_Writer()
 assert int(w.Transfer(g.compound(parts),g.STEPControl_AsIs))==1 and int(w.Write(name))==1
 arr=get(name)
 assert len(arr)==len(parts)
 for i,(q,s) in enumerate(zip(arr,parts)):
  assert valid(q)[:2]==(1,True)
  print('delta',i,vol(s)-vol(q),flush=True);assert abs(vol(s)-vol(q))<.01
 return arr
def turn(n):
 a=n*pi/3;c=math.cos(a);s=math.sin(a)
 return xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
def tab(name,rows):
 with open(name,'w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def build():
 shell=readmotor()[2]
 mask=g.block(-66,-8.5,-66,132,12,132)
 for n in range(6):
  mask=g.union(mask,g.tx(g.block(49.6,-33,-6,12,25,12),turn(n)))
 print("mask finished",flush=True)
 alu=share(shell,mask);poly=cut(shell,mask)
 for v in (shell,alu,poly): print(g.box(v),valid(v),vol(v),flush=True)
 assert valid(alu)[:2]==valid(poly)[:2]==(1,True)
 assert abs(vol(alu)+vol(poly)-vol(shell))<.01
 arr=export('P6.step',[alu,poly])
 print('common',V(share(*arr)),flush=True)
 return arr
if __name__=='__main__':build()


