from merge11 import *
u=get('head/Head11.step');rows=[]
for i,j in combinations(range(len(u)),2):
 a,b=g.box(u[i]),g.box(u[j])
 if all(max(a[x]-b[x+3],b[x]-a[x+3])<.001 for x in range(3)):
  v=common6(u[i],u[j]);how='boolean'
 else:v=0;how='box'
 rows.append(dict(i=i,j=j,v=v,how=how))
 if v>1e-6:print(i,j,v)
print(len(rows),sum(r['how']=='boolean' for r in rows),max(r['v'] for r in rows))
out10('servicePairs.csv',rows)
