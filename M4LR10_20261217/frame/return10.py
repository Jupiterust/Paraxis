from thermal10 import *
from math import sqrt
# Instantaneous thermal jump, held final temperature, fixed frame load and rest conditions.
def jump(start,end):
 t0,G0,x0,p0=start
 t1,G1,x1,p1=end
 pinit=k*np.maximum(-(G1+D@x0),0.)
 dx=x1-x0
 delta=f@dx+((pinit**2-p1**2).sum(0))/(2*k)
 w=(pinit-p1)**2
 assert (delta-w.sum(0)/(2*k)).min()>-1e-8 and delta.min()>-1e-8
 delta=np.maximum(delta,0)
 dp=np.sqrt(2*k*delta)
 lim=p1.max(0)+dp
 gain=np.argmax(delta)
 return dict(start=t0,end=t1,step=t1-t0,ix=a['ix'][gain],flip=a['flip'][gain],count=len(delta),Umax=delta.max(),dP=dp.max(),peakInit=pinit.max(),peakEnd=p1.max(),upper=lim.max(),speed=np.sqrt(2e3*delta.max()/(6.934317/9.81)),res=(w.sum(0)/(2*k)-delta).max())
def cg(x,cg):
 return x[2]+(x[3]*cg[1]-x[4]*cg[0])/100
k=1000
grid=[];steps=[];order=[];samples=[]
for tag in ['RN','RS','RF','RE']:
 a=dict(np.load('../'+tag+'_tray.npz'))
 base={t:fit(a,t) for t in range(-60,11)}
 for h in [0,.07,.08]:
  seq=[];st=[];mem=[];last=None
  for t,ms in base.items():
   D,G,L,M,Y=ms
   r,x,p=calc(a,t,ms,h=h)
   assert r['fails']==0
   G=G+((L[:,0]==110)*h)[:,None]
   assert np.max(abs(k*np.maximum(-G-D@x,0)-p))<1e-8
   f=np.r_[W,np.cross(cg0,W)/100]
   seq.append((t,G,x,p))
   st.append((p.reshape(4,16,104).sum(1)>1e-7))
   mem.append(p>1e-7)
   row=dict(tag=tag,**r)
   if last:
    _,G0,x0,p0=last
    corner=G+D@x
    d=G0+D@x0-corner
    switched=(p0<=1e-7)&(p>1e-7)
    row.update(close=np.max(d),touch=np.max(d[switched],initial=0),entry=switched.sum(),rateCG=np.max(abs(cg(x-x0,cg0))))
   else:row.update(close=0,touch=0,entry=0,rateCG=0)
   grid.append(row);last=seq[-1]
   if t in [-60,-50,-40,-20,-10,0,10]:
    for j in range(104):
     samples.append(dict(tag=tag,h=h,t=t,ix=a['ix'][j],flip=a['flip'][j],**dict(zip(['x','y','z','rx100','ry100','rz100'],x[:,j])),**dict(zip('ABCD',p[:,j].reshape(4,16).sum(1))),ids='|'.join(str(i)for i in np.flatnonzero(p[:,j]>1e-7))))
  for j in range(104):
   states=[''.join(v for v,flag in zip('ABCD',x[:,j]) if flag) for x in st]
   def turns(i):return i==0 or states[i-1]!=states[i]
   order.append(dict(tag=tag,h=h,ix=a['ix'][j],flip=a['flip'][j],path='>'.join(x for i,x in enumerate(states)if turns(i)),at='|'.join(str(i-60)for i in range(len(states)) if turns(i)),entries=int(np.count_nonzero(np.diff(np.array(mem)[:,:,j].astype(int),axis=0)>0))))
  for gap in [1,5,15,60]:
   for start,end in zip(seq,seq[gap:]):steps.append(dict(tag=tag,h=h,**jump(start,end)))
  print(tag,h,flush=True)
wr('cycle',grid);wr('step',steps);wr('order',order);wr('sample',samples)
from collections import Counter
for h in [0,.07,.08]:
 print(h,Counter(r['path']for r in order if r['h']==h))
 for g in [1,5,15,60]:
  sub=[r for r in steps if r['h']==h and r['step']==g]
  print(g,*(round(float(max(r[k]for r in sub)),6)for k in ('Umax','upper','speed')))

