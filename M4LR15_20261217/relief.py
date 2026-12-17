from build15 import *
import math
if __name__=='__main__':
 old={i:q for i,(q,x)in loadset('J15D_fitted').items()}
 change={};check=[]
 for key in keys:
  T=axis(*key);a,b=dims(key)
  name=key+'_cap'
  orig=g.tx(old[name],np.linalg.inv(T))
  mod=g.cut(orig,g.cyl(5.58,a-2.35,.21))
  change[name]=g.tx(simple(mod),T)
  check.append(dict(station=key,removed=precision(orig)[0]-precision(mod)[0],predicted=math.pi*(5.58**2-5.2**2)*.05))
 out10('removed.csv',check)
 assert max(abs(r['removed']-r['predicted'])for r in check)<1e-6
 trial=export('J15D35_fitted',{**old,**change})
 pairs('jointPairsD35',trial,change)
 rows=[]
 for i in range(228,244):
  G=i/100
  rows.append(dict(G=G,width=G-2.05,wall=2.58-G,worstWall=2.58-G-.01-.01-.005,
    cutter=G-2.05-.02-(.5/16+(5.51-5.195)/math.sqrt(3)),dMass=4*.00785*math.pi*(5.58**2-5.2**2)*(2.30-G)))
 out10('allocation.csv',rows)

