from tray import *
d=build();w=readcsv(B/'bay/bounds.csv')
p={r['id']:z for r,z in zip(readcsv(B/'readM.csv'),get(B/'L02M.step'),strict=True)}
m=sims()
out=[]
def chk(k,q,n,v):
 r=np.array(g.box(q)).reshape(2,3);s=np.array(g.box(v)).reshape(2,3)
 b=max(max(r[0]-s[1]),max(s[0]-r[1]))
 if b<1e-5:
  dist=g.dist(q,v)
  hit=common6(q,v)if dist<1e-5 else 0
  print(k,n,dist,hit,flush=True)
  out.append(dict(a=k,b=n,d=dist,hit=hit))
for (k,q),(n,v) in combinations(d.items(),2):chk(k,q,n,v)
for k,q in d.items():
 for n,v in p.items():chk(k,q,n,v)
for z in w:
 if z['scene']=='frameB':continue
 s=np.array([z[k]for k in 'xyzXYZ'],float).reshape(2,3)
 for k,q in d.items():
  r=np.array(g.box(q)).reshape(2,3)
  b=max(max(r[0]-s[1]),max(s[0]-r[1]))
  if b<1e-5:
   side=z['part'][0];n=z['part'][1:];T=poses(scenes[z['scene']],side,m)[n]
   chk(k,q,z['scene']+'_'+side+n,g.tx(m[n],T))
out10('touch.csv',out)
print(min([x['d'] for x in out if 'M' in x['b']]or [0]),max(x['hit'] for x in out))

