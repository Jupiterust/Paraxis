from short12 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2,gp_Dir,gp_Pnt
l13=d.parent/'M4LR13_20261217'
def construct(key,old):
 T=axis(*key);a,b=dims(key);z=a-3.40
 def local(i):return g.tx(old[key+'_'+i],np.linalg.inv(T))
 # shortened OD11 land, shrink bore locally, gradual internal taper
 q=g.cut(local('monobloc'),g.ring(6,5.15,a-2.31,.31))
 q=g.union(q,g.ring(4.2,3.4,a-5.35,6.51))
 q=g.cut(q,g.cyl(3.5,a-5.5,5.66))
 cone=BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0,0,a+.16),gp_Dir(0,0,1)),3.5,4,1).Shape()
 q=g.cut(q,cone)
 def cross(r):return g.cyl(r,z,24,-12,0,(1,0,0))
 sh=simple(g.cut(q,cross(.815)))
 # two precision pilots separated by clearance at cross-hole; keep original boss
 c=local('cap')
 for t,h in [(2.50,.30),(5.,.70)]:
  c=g.union(c,g.ring(5.75,5.155,a-t,h))
 c=g.cut(c,g.ring(5.58,5.10,a-2.20,.20))
 c=simple(g.cut(g.cut(c,cross(.82)),g.cyl(.95,z,.90,7.50,0,(1,0,0))))
 return {key+'_monobloc':g.tx(sh,T),key+'_cap':g.tx(c,T)}
if __name__=='__main__':
 old={i:q for i,(q,x)in loadset(l13/'J13C_fitted').items()}
 news={}
 for key in keys:news.update(construct(key,old))
 changes=export('changes14',news)
 trial=export('J14C_fitted',{**old,**changes})
 pairs('jointPairs',trial,changes)
 # Only the eight modified components differ from L13C
 full={i:q for i,(q,x)in loadset(l13/'L13C_E0').items()}
 assert changes.keys()<=full.keys()
 full=export('L14C_E0',{**full,**changes})
 pairs('pairs14',full,changes)

