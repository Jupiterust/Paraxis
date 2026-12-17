from form import *
from itertools import combinations
P=Path("E:/Paraxis/M4LR3_20261216/tray")
def build():
 d={r['id']:v for r,v in zip(readcsv(P/'split.csv'),get(P/'split.step'),strict=True)}
 # Trim free rail tails to 1 mm beyond the board boxes
 for i in [-1,1]:
  k='runner'+str(i)
  d[k]=simple(g.BRepAlgoAPI_Common(d[k],g.block(-26,-156,100,52,312,15)).Shape())
 def join(k,add):d[k]=g.union(d[k],add)
 for sg in (-1,1):
  y=sg*88
  for b in (110,170):
   l=str(sg)+'_'+str(b);cap='cap'+l
   for sign in (-1,1):
    low='under'+l+('a' if sign<0 else 'b')*(b==110)
    if b==110:
     l0=13.5 if sign>0 else -18.8
     join(cap,box(b,72,y-2.5,l0,1,5,5.3))
     join(low,box(b,69.5,y-2.5,l0,2.5,5,5.3))
     def cyl(r,u,L):
      return g.tx(g.cyl(r,u,L,-sign*16.15,y),orient(b-90))
     # n'=-t, t'=n
     st=73.
    else:
     l0=83.5 if sign>0 else 55.2
     join(cap,box(b,l0,y-2.5,-1.5,5.3,5,1.5))
     join(low,box(b,l0,y-2.5,0,5.3,5,2.5))
     def cyl(r,u,L):
      return disk(b,l0+2.65,y,-u-L,L,r)
     st=1.5
    d[cap]=simple(g.cut(d[cap],cyl(1.10,st-1.51,1.6)))
    d[low]=simple(g.cut(d[low],cyl(1.,st-4.1,3.15)))
    d['bolt'+l+'_'+str(sign)]=simple(g.union(cyl(1,st-4,4),cyl(1.90,st,1.5)))
   # split faces abut, relief separates bore from beam. Fixed datum -88 only.
   keys=[cap]+['under'+l+tail for tail in (['a','b'] if b==110 else [''])]
   # Restore n walls to .65 outside the center of the 110-degree cap at the strut.
   for i in [-1,1]:
    N=60.17 if i<0 else 83.25
    if b==110:
     if i<0:
      for key,u0 in zip(keys[1:],[-13.5,0]):join(key,box(b,N,y-5,u0,.58,10,13.5))
     else:
      for u0 in [-13.5,6.0]:join(cap,box(b,N,y-5,u0,.58,10,7.5))
    else:
     for key,u0 in zip(keys,[-13.5,0]):join(key,box(b,N,y-5,u0,.58,10,13.5))
   stand='stand'+l
   roof=box(b,83.25,y-5,-13.5,1.43,10,27) if b==110 else box(b,60.17,y-5,-14.50,23.66,10,1.25)
   join(cap,roof)
   d[stand]=simple(g.cut(d[stand],roof))
   gap=.065 if sg==-1 else .100
   for k in keys:
    d[k]=simple(g.cut(d[k],box(b,60.82,y-7,-13-gap,22.36,14,26+2*gap)))
   if sg==-1:
    for j in [-1,1]:
     for sign in [-1,1]:
      k=cap if b==110 else "under"+l
      s=sign if b==110 else 1
      n=74.75 if b==110 else 63 if sign<0 else 74
      join(k,box(b,n,min(y,y+j*8),13.065 if s>0 else -14.065,7.5,8,1))
      a=6.16 if b==110 else 6.40
      join(k,box(b,n,min(y+j*a,y+j*8),12.58 if s>0 else -13.33,7.5,8-a,.75))
      d[k]=simple(d[k])
 return d
if __name__=='__main__':
 d=build();save('roof',list(d.values()))
 out=[]
 for i,((k,q),v) in enumerate(zip(d.items(),get('roof.step'),strict=True)):
  assert valid(v)[:2]==(1,True) and abs(vol(v)-vol(q))<1e-5
  m,x,y,z=props(v)
  out.append(dict(id=k,g=0 if i<5 else (m*7.85/2.7 if k.startswith('bolt') else m),V=vol(v),cx=x,cy=y,cz=z,**dict(zip('xyzXYZ',g.box(v)))))
 out10('roof.csv',out)
 print('mass',sum(r['g']for r in out),flush=True)
 hits=[]
 for (k,q),(n,v) in combinations(d.items(),2):
  r=np.array(g.box(q)).reshape(2,3);s=np.array(g.box(v)).reshape(2,3)
  if max(max(r[0]-s[1]),max(s[0]-r[1]))<1e-5: hits.append(dict(a=k,b=n,hit=common6(q,v)))
 out10('rtouch.csv',hits);print(max(hits,key=lambda z:z['hit']),flush=True)

