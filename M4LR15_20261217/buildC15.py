from build15 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2,gp_Dir,gp_Pnt
if __name__=='__main__':
 old={i:q for i,(q,x)in loadset('J15B_fitted').items()}
 ch={}
 for key in keys:
  T=axis(*key);a,b=dims(key)
  def local(i):return g.tx(old[key+'_'+i],np.linalg.inv(T))
  sh=g.cut(local('monobloc'),g.ring(6.3,5.15,a+.14,.31))
  sh=g.union(sh,g.ring(4.2,3.4,a+.10,1.35))
  sh=g.cut(sh,g.cyl(3.5,a,.45))
  sh=g.cut(sh,BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0,0,a+.45),gp_Dir(0,0,1)),3.5,4,1).Shape())
  cap=g.cut(local('cap'),g.cyl(5.58,a-5.1,3.05))
  ch.update({key+'_monobloc':g.tx(simple(sh),T),key+'_cap':g.tx(simple(cap),T)})
 ch=export('changes15C',ch)
 trial=export('J15C_fitted',{**old,**ch})
 pairs('jointPairsC',trial,ch)
 full={i:q for i,(q,x)in loadset(l14/'L14C_E0').items()}
 assert ch.keys()<=full.keys()
 full=export('L15C_E0',{**full,**ch})
 pairs('pairs15C',full,ch)

