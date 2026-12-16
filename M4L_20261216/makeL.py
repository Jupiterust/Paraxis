from baseL import *
from math import cos,sin,radians
angles=[110,170]
def orient(b):
 t=radians(b);return xf(np.array([[cos(t),0,-sin(t)],[0,1,0],[sin(t),0,cos(t)]]))
def box(b,x,y,z,l,w,h):return g.tx(g.block(x,y,z,l,w,h),orient(b))
def mid(k):return (A[k]@[0,-41.1,0,1])[1]
def rail(b,t=1.,d=22,w=26):
 return g.cut(box(b,61,-254,-w/2,d,508,w),box(b,61+t,-255,t-w/2,d-2*t,510,w-2*t))
def fixture(k,thick=8,width=22):
 # step only beyond original K12S R57.4 relief
 q=g.tx(local[15],A[k]);y=mid(k)
 for b in angles:
  a=box(b,52.2,y-1,-width/2,8.8,2,width)
  a=g.union(a,box(b,57.8,y-thick/2,-width/2,3.2,thick,width))
  q=g.union(q,a)
  assert valid(q)[:2]==(1,True)
 return q
def props(q):
 p=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(q,p)
 return np.array([p.Mass()*.0027,*p.CentreOfMass().Coord()])
def save(k,items):
 v=g.compound(items);w=g.STEPControl_Writer();assert int(w.Transfer(v,g.STEPControl_AsIs))==1 and int(w.Write(k+'.step'))==1; r=get(k+'.step');print(k,len(r),len(items),sum(vol(x) for x in r)-sum(vol(x)for x in items),flush=True)
 assert len(r)==len(items)
 print(k,len(r),max(abs(vol(x)-vol(y))for x,y in zip(r,items)),flush=True)
def create():
 parts=models()
 parts={k:v for k,v in parts.items() if not(k.endswith('_2')and k.startswith('M'))}
 d={}; tags=[]
 for s in 'LR':
  TT=poses(ref,s,[k for k in parts if k[0]!='F'])
  for k,v in parts.items():
   if k.startswith('F') and k.endswith('_0'):continue
   T=A[s+k[1]] if k.startswith('F')else TT[k]
   d[s+k]=g.tx(v,T)
  for j in '1234':
   for ix,x in enumerate(local[:14]):d[s+'X'+j+'_'+str(ix)]=g.tx(x,A[s+j])
 print('host',len(d),flush=True)
 return d
if __name__=='__main__':
 d={'seat'+k:fixture(k) for k in A}
 for b in angles:d['rail'+str(b)]=rail(b)
 save('L01_frame',list(d.values()))
 arr=[]
 for k,v in d.items():
  m,x,y,z=props(v);arr.append(dict(id=k,grams=m,x=x,y=y,z=z))
 out10('frame.csv',arr)
 print(arr,flush=True)
 for j in '1234':
  q=d['seatL'+j]
  for i in range(16,22):
   v=g.tx(local[i],A['L'+j]);V=common6(v,q)
   assert V<1e-6,(i,j,V)
  save('seat'+j,[q])
 allp={**d,**create()}
 out10('assembly.csv',[dict(id=k,mm3=vol(v))for k,v in allp.items()])
 save('L01_E0',list(allp.values()))
