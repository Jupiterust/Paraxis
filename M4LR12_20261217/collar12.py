from j12 import *
f=loadset('L12S_E0')
parts={k:q for k,(q,x) in f.items()};new={}
rr=[]
for key in keys:
 T=axis(*key);a,b=dims(key)
 def ring(x):
  def c(r,s,n):return g.cyl(r,a-3.4,n,s,0,(1,0,0))
  return g.tx(g.cut(c(1.32,x,.33),c(.835,x-.1,.53)),T)
 def shift(i,x):
  return g.tx(parts[key+'_'+i],xf(np.eye(3),T[:3,:3]@np.array([x,0,0])))
 new[key+'_guard']=ring(7.66)
 for tag in ['fit','no_guard','guard','strip_play']:
  for u in ([.511,.513]if tag=='no_guard'else [.139,.141]if tag=='guard'else [.215,.217] if tag=='strip_play' else [0]):
   if tag=='fit':vs=[common6(ring(7.66),shift(k,0))for k in ('cap','tab','pull')]
   elif tag=='no_guard':vs=[common6(shift('tab',-u),shift('cap',0))]
   else:
    slack=.076 if tag=='strip_play'else 0
    vs=[common6(shift('tab',slack-u),ring(7.6)),common6(shift('pull',-u),shift('tab',slack-u))]
   rr.append(dict(key=key,tag=tag,u=u,V=sum(vs)))
out10('stop.csv',rr)
print('stop',rr[:7],flush=True)
sol=export('J12G',new)
pairs('guards',{**parts,**sol},sol)
# static occupied zones of the previous fine tool versus guard after pin insertion
for key in keys:
 T=axis(*key);a,b=dims(key)
 for side in [-1,1]:
  tool=g.tx(g.cyl(.5,a-3.4,8,8.25,side*1.42,(0,side,0)),T)
  print(key,side,g.dist(tool,sol[key+'_guard']),common6(tool,sol[key+'_guard']))

