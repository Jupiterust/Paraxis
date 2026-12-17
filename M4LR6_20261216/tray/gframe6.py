from gdatum6 import *
C=Path("E:/Paraxis/M4LR3_20261216")
D=Path("E:/Paraxis/M4LR4_20261216")
data={r['id']:q for r,q in zip(readcsv('guide.csv'),get('guide.step'),strict=True)}
out=[]
for tag,path in [('I',C),('R',D)]:
 frame={r['id']:q for r,q in zip(readcsv(path/('read'+tag+'.csv')),get(path/('L0'+('3' if tag=='I' else '4')+tag+'.step')),strict=True)}
 for name,v in frame.items():
  a=np.array(g.box(v)).reshape(2,3)
  for k,q in data.items():
   b=np.array(g.box(q)).reshape(2,3)
   if max(max(a[0]-b[1]),max(b[0]-a[1]))>1:continue
   d=g.dist(q,v);h=common6(q,v) if d<1e-5 else 0
   out.append(dict(tag=tag,name=name,item=k,dist=d,common=h))
 out10('gframe.csv',out)
 here=[r for r in out if r['tag']==tag]
 print(tag,len(here),min(here,key=lambda r:r['dist']),max(here,key=lambda r:r['common']),flush=True)
print('R positives',len([x for x in out if x['tag']=='R'and x['common']>1e-6]))
