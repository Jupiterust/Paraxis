from bay import *
d=sims()
parts=build()
memo={}
rows=[]
for key,t in scenes.items():
 for side in 'LR':
  for k,T in poses(t,side,d).items():
   if k[0]=='R':continue
   uid=(k,*T.ravel())
   if uid not in memo:memo[uid]=g.box(g.tx(d[k],T))
   lo,hi=np.array(memo[uid]).reshape(2,3)
   for n,q in parts.items():
    r,s=np.array(g.box(q)).reshape(2,3)
    b=max(max(r-hi),max((lo-s)[:2]))
    rows.append(dict(scene=key,host=side+k,bay=n,gap=b))
 print(key,len(rows),flush=True)
out10('exact.csv',rows)
for n in parts: print(n,min((r for r in rows if r['bay']==n),key=lambda r:r['gap']))
assert min(r['gap']for r in rows)>0

