from merge10 import *
from itertools import product
a=assembly();f=parts8()
assert len(a)==138 and len(f)==14
motor=readmotor()
def intersect(x,y):
 u,v=g.box(x),g.box(y)
 if max(max(u[i]-v[i+3],v[i]-u[i+3]) for i in range(3))>.01:return None
 return common6(x,y)
r=[]
for i,z in enumerate(f):
 for j in [3,*range(4,90),*range(114,122)]:
  c=intersect(z,a[j])
  if c is not None:r.append(dict(i=i,j=j,v=c))
out10('corepairs.csv',r)
print('internal',len(r),[(v['i'],v['j'],v['v']) for v in r if v['v']>1e-6],flush=True)
