"""Input arm using local master frame in E:/Paraxis/M4K2R2_20261216/design.py"""
import sys
from pathlib import Path
K3=Path('E:/Paraxis/M4K2R2_20261216')
sys.path.append(str(K3))
from design import *
# radial distance, near face, far face, tangential width
profile={
'C':[(20.2,56,62,25),(22,56,65,22),(35,56,65,19),(50,56,64.7,18.5),(55,56,64.7,18),(58,56,66.5,17),(61,58,70,15),(65,66,76,12)],
'D':[(20.2,69,75,22),(22,66.8,75,18.5),(35,66.9,75,17.5),(49,66.8,75,18),(55,66.8,75,20),(57.9,66.85,75.1,20),(59.1,67,79.8,20),(62,67,84.5,16),(65,71,86,14),(68,77,91,12)]}
def sleeve(tab):
 b=BRepOffsetAPI_ThruSections(True,True,1e-7)
 for x,lo,hi,w in tab:
  p=BRepBuilderAPI_MakePolygon()
  for y,z in [(lo,-w/2),(hi,-w/2),(hi,w/2),(lo,w/2)]:p.Add(gp_Pnt(x,y,z))
  p.Close();b.AddWire(p.Wire())
 b.CheckCompatibility(False);b.Build();assert b.IsDone()
 return b.Shape()
def mk4(j,i):
 x=pair(j)[0]
 h=mkMaster(j,i)
 r=g.union(h,g.tx(sleeve(profile[j]),flat(j)))
 if j=='D':r=g.cut(r,ax(60,x-3,9.55))
 if j=='C':r=g.cut(g.cut(r,ax(76,81,7.25)),ax(87,101,10.6))
 r=g.cut(r,ax(x-6,x+27,6))
 assert valid(r)[:2]==(1,True),(j,i,valid(r))
 return r
if __name__=='__main__':
 for j in 'CD':
  for i in [2,3]:print(j,i,valid(mk4(j,i)),flush=True)





