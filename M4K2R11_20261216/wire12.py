from plate12 import *
s=math.sin(math.radians(20));c=math.cos(math.radians(20))
T=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
wire=get(k4/'fixed/WireEnvelope.step')[0]
out=[]
for m in (0,.25,.50,1):
 for L in (0,5,15,25):
  v=g.tx(g.union(g.block(26.6-m,-48.2-L,-5.8-m,9+2*m,2.9+L,11.6+2*m),g.block(35-m,-47.9-L,-2-m,27+2*m,2.3+L,4+2*m)),T)
  if not m and not L:print('diff',vol(v)+vol(wire)-2*common6(v,wire))
  if not m and not L:
   parts={'S':get('K12S_local.step')[15],'R':get('K12R_local.step')[15],'H':read11('Head11')[15],'L':get('lock/Lock12.step')[15]}
   for j,h in enumerate(get('K12S_local.step')[16:]):parts['bolt'+str(j)]=h
  for name,p in parts.items():
   out.append(dict(dm=m,L=L,name=name,gap=g.dist(v,p),hit=common6(v,p)if near(v,p)else 0))
 print(m,min(q['gap']for q in out if q['dm']==m),flush=True)
out10('wire.csv',out)

