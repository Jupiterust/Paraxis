from form import *
from itertools import combinations
B=Path('E:/Paraxis/M4LR2_20261216')
def build(h=.50):
 d={r['id']:q for r,q in zip(readcsv(B/'bay/bay.csv'),get(B/'bay/bay.step'),strict=True) if r['id'].startswith(('BAT','CPU','PWR','trunk'))}
 for j in (-1,1):
  y=j*88
  d['runner'+str(j)]=g.cut(g.block(21*j-4,-159,104,8,318,6),g.block(21*j-4+h,-160,104+h,8-2*h,320,6-2*h))
  d['bar'+str(j)]=g.cut(g.block(-78,y-5,96,143,10,8),g.block(-79,y-5+h,96+h,145,10-2*h,8-2*h))
  for b in [110,170]:
   sleeve=box(b,61-h,y-5,-13-h,22+2*h,10,26+2*h)
   band=g.cut(sleeve,box(b,61,y-6,-13,22,12,26))
   # separable 2 half-strips along n or t as envelope only
   cut=box(b,72,y-6,-15,13,12,30) if b==110 else box(b,60,y-6,-15,24,12,15)
   k=str(j)+'_'+str(b)
   d['under'+k]=simple(g.cut(band,cut))
   d['cap'+k]=simple(g.BRepAlgoAPI_Common(band,cut).Shape())
   x0=(83+h)*cos(radians(110)) if b==110 else 72*cos(radians(170))+(13+h)*sin(radians(170))
   z0=68 if b==110 else 17
   tube=g.cut(g.block(x0-5,y-5,z0,10,10,96-z0),g.block(x0-5+h,y-5+h,z0-1,10-2*h,10-2*h,98-z0))
   d['stand'+k]=simple(g.cut(tube,box(b,58,y-6,-24,25+h,12,48) if b==110 else box(b,50,y-6,-13-h,44,12,50)))
 return d
def make():
 d=build()
 save('tray',list(d.values()))
 rows=[]
 for i,((k,q),v) in enumerate(zip(d.items(),get('tray.step'),strict=True)):
  assert valid(v)[:2]==(1,True) and abs(vol(v)-vol(q))<1e-5
  m,x,y,z=props(v)
  rows.append(dict(id=k,g=0 if i<5 else m,V=vol(v),cx=x,cy=y,cz=z,**dict(zip('xyzXYZ',g.box(v)))))
 out10('tray.csv',rows)
 print('mass',sum(r['g'] for r in rows),flush=True)
if __name__=='__main__':make()

