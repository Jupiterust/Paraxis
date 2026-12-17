from retain13 import *
e=Path("E:/Paraxis/M4LR12_20261217")
src={r['id']:v for r,v in zip(readcsv(e/'L12S_E0.csv'),get(e/'L12S_E0.step'),strict=True)}
rows=[]
for b in angles:
 for k,y in zip(A,stations):
  t=16.15-(.8 if strong(k[-1],b)else 0)
  tsgn=1 if b==110 else -1
  d=1 if k[0]=='L' else -1
  m=xf(np.diag([d*tsgn,d,tsgn]),[72,y,tsgn*t])
  for x in [-5.5,5.5]:
   for r,R in [(2.375,2.685),(2.370-.0825,2.690+.0825)]:
    z=g.cut(g.cyl(R,-.105,.10,x,0),g.cyl(r,-.11,.12,x,0))
    sh=g.tx(g.tx(z,m),orient(b))
    a=precision(z)[0];v=common6(sh,src['seat'+k])
    rows.append(dict(station=k,angle=b,x=x,r=r,R=R,V=a,Vseat=v,frac=v/a))
out10('land.csv',rows);print(len(rows),min(rows,key=lambda r:r['frac']))



