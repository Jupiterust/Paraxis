from verify11 import *
rows=[]
for n in ['Head11','Lock11']:
 a=get(n+'.step');w=bolt(3.2,P,-.08,25)
 for z in [-2.58,2.58]:w=g.union(w,bolt(.5,[53,0,z],-1.38,1))
 for j in range(6):
  t=move(w,j)
  for i in [0,2+2*j]:
   rows.append(dict(name=n,j=j,i=i,d=g.dist(t,a[i])))
out10('front.csv',rows)
print(min(rows,key=lambda v:v['d']))
assert min(q['d'] for q in rows)>.01999

