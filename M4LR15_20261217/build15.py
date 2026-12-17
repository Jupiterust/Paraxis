from short12 import *
l14=d.parent/'M4LR14_20261217'
def construct(key,old,tag):
 T=axis(*key);a,b=dims(key)
 def local(i):return g.tx(old[key+'_'+i],np.linalg.inv(T))
 sh=local('monobloc')
 cap=local('cap')
 # J15A drops both lands. J15B redistributes blind-end clearance and thread.
 cap=g.cut(cap,g.cyl(5.20,a-5.2,3.0))
 if tag=='B':
  sh=g.union(sh,g.ring(5.50,4.5,a-2.05,1.85))
  cap=g.union(cap,g.ring(5.65,5.51,a-2.05,.10))
  cap=g.cut(cap,g.cyl(5.58,a-2.30,.25))
 return {key+'_monobloc':g.tx(simple(sh),T),key+'_cap':g.tx(simple(cap),T)}
if __name__=='__main__':
 old={i:q for i,(q,x)in loadset(l14/'J14C_fitted').items()}
 for tag in 'AB':
  news={}
  for key in keys:news.update(construct(key,old,tag))
  changes=export('changes15'+tag,news)
  trial=export('J15'+tag+'_fitted',{**old,**changes})
  pairs('jointPairs'+tag,trial,changes)
 full={i:q for i,(q,x)in loadset(l14/'L14C_E0').items()}
 assert changes.keys()<=full.keys()
 full=export('L15B_E0',{**full,**changes})
 pairs('pairs15',full,changes)

