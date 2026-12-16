from core6 import *
from math import pi
from itertools import combinations
k6=Path('E:/Paraxis/M4K2R5_20261216')
check(k6/'SHA256.txt','81C3FC1310F979E54D5DC6AB50453F3219CCCF2AE291D609A491B0BB4672ECBC')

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
