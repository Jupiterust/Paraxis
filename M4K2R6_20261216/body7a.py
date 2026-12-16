from common7 import *
from itertools import product
a=assembly();f=get('light/P7A.step')
assert len(a)==138 and len(f)==20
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
save7('corepairs.csv',r)
print('internal',len(r),[(v['i'],v['j'],v['v']) for v in r if v['v']>1e-6],flush=True)
g0=vol(motor[2]);al=vol(f[0]);pol=vol(f[1])
old_screw=sum(vol(a[h]) for h in (107,*range(127,132)))
old_bushing=sum(vol(a[h]) for h in (1,2,*range(90,95)))
print('al',al,'pol',pol,'origshell',g0,'6 old screws',old_screw,'bush',old_bushing,flush=True)
print('bushmatches',[(i,round(vol(z),2),g.box(z)[1])for i,z in enumerate(a)if abs(vol(z)-vol(a[1]))<1e-4])
for k in [0,1]:
 print('retained volume',k,vol(f[k]),common6(f[k],motor[2]),flush=True)
for k in [2,3]:print('screw',k,common6(f[k],motor[2]),flush=True)

