from lock11 import *
from itertools import combinations
def near(a,b):
 v,w=g.box(a),g.box(b);return all(max(v[j]-w[j+3],w[j]-v[j+3])<=.001 for j in range(3))
def mass(a):
 return sum(vol(v)*(.0027 if i in [0,14,15] else .0014 if i==1 else .00785)for i,v in enumerate(a) if i<16 or i>=22)
if __name__=='__main__':
 print('old',mass(get(k10/'serviceB.step')),flush=True)
 out=[];dr=[];pins=[]
 for fn in ['Head11','Lock11']:
  a=get(fn+'.step')
  print(fn,len(a),mass(a),flush=True)
  for i,j in combinations(range(len(a)),2):
   if not near(a[i],a[j]):continue
   v=common6(a[i],a[j]);out.append(dict(name=fn,i=i,j=j,overlap=v))
   if v>1e-6:print('overlap',i,j,v,flush=True)
  print(len(out),flush=True)
  for j in range(6):
   tip=hx(2.4,-40.0,-38.55,0 if fn=='Head11' else phase[j])
   driver=move(g.union(tip,bolt(1.6,P,-65,-40.0)),j)
   for i,t in enumerate(a[:22 if fn=='Head11' else 15]):
    d=g.dist(driver,t)
    dr.append(dict(name=fn,i=i,j=j,d=d))
   if fn=='Lock11':
    u=a[22+j]
    for i in [3+2*j,14,15]:
     pins.append(dict(j=j,i=i,d=g.dist(u,a[i])))
  print('tool',min(t['d']for t in dr),flush=True)
 out10('pairs.csv',out);out10('tools.csv',dr);out10('pins.csv',pins)
 assert max(q['overlap']for q in out)<1e-6
 assert min(q['d']for q in dr)>.04999 and min(q['d']for q in pins)>.00999

