from shop9 import *
s=get('P9E.step')[0]
rows=[]
for j in range(6):
 for ang in [15,30,45]:
  a=turn(j+ang/60)
  # swept union for radial straight with end discs conservative square
  z=g.tx(g.block(27,-38,-4,36,30.5,8),a)
  v=V(share(s,z))
  rows.append(dict(j=j,az=ang,d=8,v=v))
  print(j,ang,v)
tab('rough.csv',rows)
assert max(x['v']for x in rows)<1e-6

