"""Dominant affine stress lines on original centroid to face; units mm, MPa for unit N."""
import csv,itertools,math
from pathlib import Path
p=Path(__file__).resolve().parent
with open(p/'net.csv',encoding='utf-8-sig') as f: data=list(csv.DictReader(f))
def stress(q):
 a,x,y,i,k,j=[float(q[z]) for z in ('A','r','y','Ir','Iy','J')]
 d=i*k-j*j
 pts=list(itertools.product([46,57.4],[-42.1,-40.1]))
 if q['name']=='R':pts += [(53+u*b,v) for u in (-1,1) for b,v in [(4,-42.1),(3.6,-44)]]
 for r,t in pts:
  b=((r-x)*i-(t-y)*j)/d
  c=((t-y)*k-(r-x)*j)/d
  for sign in [-1,1]:
   yield sign*(1/a+b*(51.7-x)+c*(-41.1-y)),sign*c
def highest(lines,t):return max(lines,key=lambda z:z[0]+z[1]*t)
rows=[]
for j in range(6):
 g={q['name']:list(stress(q)) for q in data if int(q['j'])==j and q['name'] in ('orig','H','R')}
 cuts={0.,1.}
 for (a,b),(x,y) in itertools.combinations(sum(g.values(),[]),2):
  if abs(b-y)>1e-10 and 1e-9<(x-a)/(b-y)<1-1e-9:cuts.add(round((x-a)/(b-y),11))
 last=None
 for l,r in zip(sorted(cuts),sorted(cuts)[1:]):
  v={k:highest(w,(l+r)/2)for k,w in g.items()}
  order='>'.join(sorted(v,key=lambda k:v[k][0]+v[k][1]*(l+r)/2))
  if (order,v)==last:rows[-1]['end']=r
  else:
   rows.append(dict(j=j,start=l,end=r,best_to_worst=order,**{k+str(i):y for k,x in v.items() for i,y in enumerate(x)}))
   last=order,v
 for k,v in g.items():
  for t in (0,1):
   x,y=highest(v,t)
   expected={'orig':[22.80,5.70],'H':[12.319,3.656],'R':[10.865,5.857]}[k][t]
   assert abs(1/(x+y*t)-expected)<.001
with open(p/'line.csv','w',encoding='utf-8-sig',newline='')as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
for row in rows:
 if row['j']==0:print(row)

