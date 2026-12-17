from tray import *
def split():
 d={}
 for k,q in build().items():
  if k.startswith('under') and k.endswith('110'):
   a=box(110,58,-110,0,30,220,16)
   d[k+'a']=simple(g.cut(q,a))
   d[k+'b']=simple(g.BRepAlgoAPI_Common(q,a).Shape())
  else:d[k]=q
 return d
if __name__=='__main__':
 d=split();save('split',list(d.values()))
 rows=[]
 for i,((k,q),v) in enumerate(zip(d.items(),get('split.step'),strict=True)):
  assert valid(v)[:2]==(1,True) and abs(vol(v)-vol(q))<1e-5
  m,x,y,z=props(v)
  rows.append(dict(id=k,g=0 if i<5 else m,V=vol(v),cx=x,cy=y,cz=z,**dict(zip('xyzXYZ',g.box(v)))))
 out10('split.csv',rows)
 print('mass',sum(r['g'] for r in rows),flush=True)
