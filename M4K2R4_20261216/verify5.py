from datum import *
a=assembly();simple=readmotor()
for x,y in zip(a,readcsv('full.csv')):assert abs(vol(x)-float(y['volume']))<1e-5
def common(u,v):
 b=g.BRepAlgoAPI_Common(u,v);assert b.IsDone()
 return sum(abs(vol(w))for w in g.walk(b.Shape(),g.TopAbs_SOLID))
ang=math.radians(-29.081279543249742);c=math.cos(ang);s=math.sin(ang)
a52=g.tx(a[52],xf(np.array([[c,0,-s],[0,1,0],[s,0,c]])))
proxy=g.tx(simple[0],xf(np.eye(3),[0,1,0]))
print('proxy difference volume',vol(a52)+vol(proxy)-2*common(a52,proxy))
for n in (41,42,51):
 for k,f in [('simple',simple[0]),('assembly',a[52])]:
  print(k,n,common(f,a[n]),g.dist(f,a[n]))
for n in (47,48):print('disk',n,common(a[42],a[n]))
for n in (95,62,61):
 print('new plate',n,common(a[n],get(d5/'plate/plate5.step')[0]))
for q in ('0','42','52','137'):
 print(q,sorted(set((r['d'],round(float(r['r']),3),round(float(r['lo']),3),round(float(r['hi']),3)) for r in readcsv('cyl.csv') if r['key']==q and (float(r['r'])<.01 or abs(float(r['r'])-16)<.001))))

