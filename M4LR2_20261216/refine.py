import flex as f
from pathlib import Path
for j in [3,1,4,2]:
 f.tag='C' if j<=2 else 'H'
 if Path(f.tag+'seat%d_1.85_pads.npz'%j).exists():continue
 if j in (4,2):
  old=f.gmsh.initialize
  def init():
   old();f.gmsh.option.setNumber('Mesh.Algorithm',5)
  f.gmsh.initialize=init
 f.seat(j,1.85)
 if j in (4,2):f.gmsh.initialize=old
from static2 import *
wr('refined',calc('M',1.85,1e5,1e4,1,0))

