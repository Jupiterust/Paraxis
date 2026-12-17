from build18 import *
from audit17 import write
f={k:q for k,(q,x) in loadset('L18C_E0').items()}
bb={k:np.array(g.box(q)).reshape(2,3)for k,q in f.items()}
out=[]
for k in keys:
 T=axis(*k);a,b=dims(k)
 for rad,start,stop in [(8.55,4.605,14),(9,4.605,14),(12,12,45),(18,12,45),(20,45,140)]:
  tool=g.tx(g.cyl(rad,a-stop,stop-start),T)
  V=np.array(g.box(tool)).reshape(2,3);count=0
  for i,j in bb.items():
   if i in (k+'_clip',k+'_monobloc',k+'_washer'):continue
   if np.max([V[0]-j[1],j[0]-V[1]])>2:continue
   v=common6(f[i],tool)
   out.append(dict(key=k,R=rad,start=start,end=stop,item=i,V=v,d=g.dist(f[i],tool)))
   count+=1
  if count==0:out.append(dict(key=k,R=rad,start=start,end=stop,item='none',V=0,d=''))
write('aisle',out)
print(len(out),[(t['key'],t['R'],t['item'])for t in out if t['V']>1e-6][:25])
