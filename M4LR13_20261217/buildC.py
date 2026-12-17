from short12 import *
twelve=d.parent/'M4LR12_20261217'
def produce():
 f=loadset(twelve/'J12S_fitted');allq={i:q for i,(q,x) in f.items()}
 mods={}
 for key in keys:
  T=axis(*key);a,b=dims(key);z=a-3.4
  # keep external pitch datum and end face a, move neck step .16
  def local(h):return g.tx(allq[key+'_'+h],np.linalg.inv(T))
  sh=local('monobloc')
  for t,l in [(.30,.46),(5.45,3.15)]:
   sh=g.cut(sh,g.ring(8,5.15,a-t,l))
  def boss(r,x,L):return g.cyl(r,z,L,x,0,(1,0,0))
  cap=g.union(local('cap'),g.ring(5.7,5.20,a-5,2.50))
  cap=g.cut(cap,g.ring(5.58,5.10,a-2.50,.20))
  cap=g.cut(g.union(cap,boss(1.26,7.25,.72)),boss(.82,-12,24))
  cap=g.cut(cap,boss(.95,7.50,.9))
  for i,q in [('cap',cap),('monobloc',sh)]:
   mods[key+'_'+i]=g.tx(simple(q),T)
 mods=export('changesC',mods)
 trial=export('J13C_fitted',{**allq,**mods})
 pairs('jointPairsC',trial,mods)
 return trial
if __name__=='__main__':
 trial=produce()
 old={i:q for i,(q,x) in loadset(twelve/'L12S_E0').items()}
 frame={i:q for i,(q,x) in loadset('frame/retain').items()}
 assert len(frame)==64 and (frame.keys()|trial.keys())<=old.keys()
 full=export('L13C_E0',{**old,**frame,**trial})
 pairs('pairsC',full,trial.keys()|frame.keys())


