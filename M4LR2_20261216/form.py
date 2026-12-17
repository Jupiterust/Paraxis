from makeL import *
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
L=Path('E:/Paraxis/M4L_20261216')
stations=[mid(k)for k in A]
rads=[66.5,77.5]
def simple(q):
 m=ShapeUpgrade_UnifySameDomain(q,True,True,False);m.Build()
 q=m.Shape()
 assert valid(q)[:2]==(1,True)
 return q
def disk(b,x,y,z,h,r):return g.tx(g.cyl(r,z,h,x,y),orient(b))
def ears(q,j,light):
 k='L'+str(j);y=mid(k);sign=-A[k][1,1]
 if light:
  # cut the back of the reinforcement, retain original 8 mm heel by local add
  s=g.block(-100,min(y+3.2*sign,y+6*sign),-100,200,2.8,200)
  for b in angles:s=g.cut(s,box(b,57.8,y-7,-16.2,4,14,32.4))
  q=g.cut(q,s)
 for b in angles:
  q=g.union(q,box(b,58,y-4,-16.15,3,8,32.30))
  for z in [-16.15,13.15]:
   q=g.union(q,box(b,58,y-6,z,24.7,12,3))
  for n in rads:q=g.cut(q,disk(b,n,y,-19,38,2.27))
 return simple(q)
def rail2(b,t=1):
 a=rail(b,t)
 for y in stations:
  for n in rads:a=g.cut(a,disk(b,n,y,-14,28,3.01))
 return simple(a)
if __name__=='__main__':
 for v in ['H','C']:
  units=[]
  for j in range(1,5):
   a=ears(get(L/('Bseat%d.step'%j))[0],j,v=='C')
   save(v+'seat'+str(j),[a])
   print(v,j,props(a),flush=True);units.append(a)
  for b in angles:units1=rail2(b);save('beam'+str(b),[units1])

