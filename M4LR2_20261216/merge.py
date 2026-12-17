from assemble import *
def kit():
 return {'bay_'+r['id']:q for r,q in zip(readcsv('bay/bay.csv'),get('bay/bay.step'),strict=True)}
def washer():
 out={}
 for b in angles:
  for k,y in zip(A,stations):
   for i,n in enumerate(rads):
    z=16.15 if b==110 else -16.35
    out[f'washer_{k}_{b}_{i}']=g.cut(disk(b,n,y,z,.20,3.5),disk(b,n,y,z-.1,.4,2.28))
 return out
if __name__=='__main__':
 d=elements('C');d.update(washer())
 out10('massCW.csv',table(d))
 d.update(create());d.update(kit())
 verify(d,'C_E0')
