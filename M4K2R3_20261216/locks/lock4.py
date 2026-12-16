from pathlib import Path
import sys
p=Path(__file__).resolve().parent
prev=Path("E:/Paraxis/M4K2R2_20261216")
sys.path.append(str(prev))
from integrate import kit
from design import pair,g,ax
def kit4(j):
 x=min(pair(j));out=kit(j)
 body=g.union(g.union(ax(x-5,x-3.35,6.8),ax(x-3.35,x+29.75,5)),ax(x+29.75,x+31.4,6.8))
 out["pin"]=g.cut(body,ax(x-6,x+32,3))
 return out

if __name__=='__main__':
 from design import mkSlave,mkMaster,valid
 for j in 'CD':
  pins=kit4(j)
  for i in [2,3]:
   pin=pins['pin']
   print(j,i,valid(pin),g.mass(pin)*.00785)
   for v in [mkMaster(j,i),mkSlave(j,i)]:
    r=g.BRepAlgoAPI_Common(v,pin)
    print(g.dist(v,pin),g.mass(r.Shape()))
