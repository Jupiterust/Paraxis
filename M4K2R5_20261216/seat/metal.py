from seat import *
def trial(a):
 cutter=g.union(disc(35.2,-4.5,.5),disc(36,-1.5,.5))
 b=intersect(a[0],cutter)
 body=g.cut(a[0],cutter)
 print('ring,shell',valid(b),valid(body),g.box(b),vol(b),vol(body),vol(a[0])-vol(body)-vol(b))
 assert valid(b)[:2]==valid(body)[:2]==(1,True)
 print('ring faces at 0',area(sliceY(b,0)))
 w=g.STEPControl_Writer();assert int(w.Transfer(b,g.STEPControl_AsIs))==1 and int(w.Write('S6.step'))==1
 q=get('S6.step');assert len(q)==1
 q=q[0]
 print('V error',vol(q)-vol(b))
 assert valid(q)[:2]==(1,True) and abs(vol(q)-vol(b))<.01
 print('PA6 intersection',volume(intersect(q,body)))
 for y,f in [(-1.5,body),(-4.5,a[42]),(-2,a[3])]:
  print('surface',y,area(intersect(sliceY(q,y),sliceY(f,y))))
 rows=[]
 for i,v in enumerate(a):
  if i==0:continue
  x=g.box(v)
  if any(x[j]>h+.1 or x[j+3]<l-.1 for j,(l,h)in enumerate([(-36,36),(-4.5,0),(-36,36)])):continue
  r=volume(intersect(q,v))
  distance=g.dist(q,v)
  print(i,r,distance)
  rows.append(dict(id=i,vol=r,gap=distance))
 save('pairs.csv',rows)
 assert max(t['vol']for t in rows)<1e-6
 print('assembly')
 z=[]
 for y in [0,.01,.2,.6,1.5,2.,2.5,3.,4.,4.5,5]:
  obj=g.tx(q,xf(np.eye(3),[0,y,0]))
  t=[]
  for i,v in [(-1,body),(41,a[41]),(42,a[42]),(52,a[52])]:
   r=volume(intersect(obj,v));t.append(r);z.append(dict(y=y,id=i,vol=r))
  print(y,t)
 save('insert.csv',z)
 assert max(v['vol']for v in z)<1.e-6
if __name__=='__main__':trial(full())

