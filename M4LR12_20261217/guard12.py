from j12 import *
from locate import move
parts=loadset("J12S_fitted")
G=loadset("J12G")
allq={k:v[0]for k,v in {**parts,**G}.items()}
export('J12G_fitted',allq)
# guard swept through +x to the tail, after removal of strip
host=loadset('L12S_E0')
sweeps=[];r=[]
for key in keys:
 T=axis(*key);a,b=dims(key)
 def core(rad):return g.cyl(rad,a-3.4,2.50,7.66,0,(1,0,0))
 sweep=g.tx(g.cut(core(1.32),core(.835)),T)
 A=np.array(g.box(sweep)).reshape(2,3)
 for name,(q,_) in host.items():
  if name==key+'_tab':continue
  B=np.array(g.box(q)).reshape(2,3)
  if max(max(A[0]-B[1]),max(B[0]-A[1]))>1:continue
  sweeps.append(dict(key=key,id=name,V=common6(q,sweep),gap=g.dist(q,sweep)))
 for s,t in scenes.items():
  v=g.tx(G[key+'_guard'][0],move(t,*key)@np.linalg.inv(T))
  q=host[key[0]+'M1_1'][0]
  r.append(dict(station=key,scene=s,gap=g.dist(v,q),V=common6(v,q)))
out10('sweepG.csv',sweeps);out10('hostG.csv',r)
print(len(sweeps),max(x['V']for x in sweeps),min(r,key=lambda t:t['gap']))

