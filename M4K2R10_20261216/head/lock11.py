from head11 import *
from merge10 import local6
def flat(s,lo,hi):
 return g.block(53+lo,-2.11,-4,hi-lo,2.30,8)
phase=[0,5,10,15,20,30]
def lock(j):return move(g.union(hx(4,-41.35,-40),hx(2.48,-40,-38.55,phase[j])),j)
if __name__=='__main__':
 a=get('Head11.step')
 o=next(i for i,k in enumerate(readcsv(k10/'K09_parts.csv'))if k['key']=='F1_0');b=g.tx(get(k10/'K09.step')[o],np.linalg.inv(I6@at6(ref,'L','F1_0')))
 old=a[0];a[15]=b
 for j in range(6):
  # double D front seating land. Trim head at y >= -2.1, preserve body
  for lo,hi in [(-4,-3.25),(3.25,4)]:
   segment=g.BRepAlgoAPI_Common(bolt(3.75,P,-2.1,0),flat(None,lo,hi)).Shape()
   a[0]=g.union(a[0],move(segment,j))
  for lo,hi in [(-4,-3.23),(3.23,4)]:a[2+2*j]=g.cut(a[2+2*j],move(flat(None,lo,hi),j))
  a[3+2*j]=move(screw(phase[j]),j)
  a[15]=g.cut(a[15],move(hx(4.04,-41.45,-40),j))
  a.append(lock(j))
  print(j,[valid(a[i]) for i in (0,15,2+2*j,3+2*j,22+j)],flush=True)
 q=savepart(g.compound(a),'Lock11.step')
 assert len(q)==28 and max(abs(vol(t)-vol(v))for t,v in zip(q,a))<1e-5
 print('ok')


