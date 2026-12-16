from verify11 import *
rows=[]
a=get('Lock11.step')
def test(item,k,j):
 for i in k:
  if near(item,a[i]):
   d=common6(item,a[i])
   print(n,j,i,d,flush=True)
   rows.append(dict(probe=n,j=j,i=i,vol=d))
# from local +y through Y=25. full envelope excluding stem shared with rear screw
for j in range(6):
 n='cap'
 t=bolt(3.68,P,-2.10,25)
 for lo,hi in [(-4,-3.23),(3.23,4)]:t=g.cut(t,g.block(53+lo,-2.11,-4,hi-lo,28,8))
 t=g.union(t,bolt(2.84,P,-4.50,-2.1))
 t=g.union(t,bolt(2.5,P,-10.6,-4.5))
 test(move(t,j),[0,1],j)
 n='pin'
 t=g.union(hx(4,-65,-40),hx(2.48,-40,-38.55,phase[j]))
 test(move(t,j),[14,3+j*2],j)
 n='shift'
 # shoulder bottomed on rear head. travel from -40 to -39.90. cap bottomed on plate -40 to -40.10
 for dy in [.1,-.1]:
  t=g.tx(a[22+j],xf(np.eye(3),[0,dy,0]))
  test(t,[14,15,3+j*2],j)
out10('access.csv',rows);assert max(v['vol'] for v in rows)<1e-6

