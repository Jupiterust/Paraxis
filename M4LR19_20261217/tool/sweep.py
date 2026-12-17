from build18 import *
import hashlib,sys
from audit17 import write
root=Path('E:/Paraxis/M4LR18_20261217')
chk={k:h for h,k in (r.split('  ',1)for r in (root/'SHA256.txt').read_text().splitlines())}
for file in ('L18C_E0.csv','L18C_E0.step','build18.py'):
 assert hashlib.sha256((root/file).read_bytes()).hexdigest().upper()==chk[file]
f={k:q for k,(q,x) in loadset(root/'L18C_E0').items()}
bb={k:np.array(g.box(q)).reshape(2,3)for k,q in f.items()}
from itertools import product
def corners(box):
 return np.array(list(product(*box.T)))
names=list(f)
corn=np.array([corners(bb[k])for k in names])
def tools(a,d):
 s=3
 r=8.55
 def B(w,y0,y1,t0,t1):
  return g.block(-w,y0,a-t1,2*w,y1-y0,t1-t0)
 # lateral feed from +y fully exceeding all parts; axial seat -3
 # x sweep fixed |x|<=r; ring t4.635..5.605. Pins t4.805..12.805
 # first stage axial approach: annular to avoid shaft except when closed
 yield 'ringFeed', B(r,-r,d+r,7.635,8.605)
 yield 'ringSeat',g.ring(r,4.545,a-8.605,3.97)
 yield 'ringClose',g.ring(r,4.286,a-5.605,.97)
 # pin paths bounded for opening and pair
 yield 'tips', B(3.8,4.65,d+7.5,4.805,15.805)
 # equivalent 90 degree lever/tube e.g. remote actuation
 for w,length,H in [(7,55,10),(5,160,7),(9,100,14)]:
  yield 'arm'+str(w),B(w,-2,d+length,12.805,15.805+H)
out=[];sums=[]
for k in keys:
 T=axis(*k);a,b=dims(k)
 for sign in (1,-1):
  U=T@np.diag([sign,sign,1,1])
  z=U[:3,:3];box=(corn-U[:3,3])@z
  lo=box.min(axis=1);hi=box.max(axis=1)
  d=round(hi[:,1].max()+12,3)
  for case,q in tools(a,d):
   p=g.tx(q,U)
   B=np.array(g.box(q)).reshape(2,3)
   clear=np.maximum(B[0]-hi,lo-B[1]).max(axis=1)
   dist=[];block=[]
   for i in np.where(clear<=1.5)[0]:
    name=names[i]
    if name==k+'_clip':continue
    v=common6(p,f[name])
    gap=g.dist(p,f[name]) if v<1e-6 else 0.
    dist.append(gap)
    if v>1e-6:block.append(name)
    out.append(dict(k=k,sign=sign,stroke=d,case=case,i=name,v=v,gap=gap))
   sums.append(dict(k=k,sign=sign,stroke=d,case=case,count=len(dist),minGap=min(dist+[1.5]),block='|'.join(block)))
   print(k,sign,case,round(sums[-1]['minGap'],3),','.join(block),flush=True)
  write('sweep',out);write('bounds',sums)

