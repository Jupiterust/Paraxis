from kit import *
from pathlib import Path
d=Path('E:/Paraxis/M4LR10_20261217')
def loadset(f):
 rs=readcsv(str(f)+'.csv')
 return {x['id']:(q,x) for x,q in zip(rs,get(str(f)+'.step'),strict=True)}
def axis(side,group):
 o=np.array([0,-125 if side=='L' else 125,0])
 a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
 u=np.array([0,1,0]);T=xf(np.column_stack((u,np.cross(a,u),a)),o)
 return T
if __name__=='__main__':
 f=loadset(d/'L10R_E0')
 for key in ['LC','LD','RC','RD']:
  T=axis(*key)
  for part in ['monobloc','washer']:
   q=g.tx(f[key+'_'+part][0],np.linalg.inv(T))
   c=np.array(g.mesh(q)).reshape(-1,3);r=np.linalg.norm(c[:,:2],axis=1)
   print(key,part,np.unique(np.round(np.c_[c[:,2],r][(c[:,2]<81)&(c[:,2]>50)],2),axis=0)[:10])
  face=g.tx(g.cyl(10.,54.,9.),T)
  box=np.array(g.box(face)).reshape(2,3)
  near=[]
  for k,(q,x) in f.items():
   if k.startswith(key+'_'):continue
   a=np.array(g.box(q)).reshape(2,3)
   if max(max(box[0]-a[1]),max(a[0]-box[1]))<4:near.append((k,g.dist(face,q)))
  print(key,sorted(near,key=lambda x:x[1])[:4])

