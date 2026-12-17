from thermal9 import *
if __name__=='__main__':
 grid=[];tilt=[];direct=[]
 for tag in ['QN','QS','QF','QE']:
  a=dict(np.load('../'+tag+'_tray.npz'))
  for dt in [*range(-60,-19),-10,0,10,20,30,40,50,60]:
   ms=fit(a,dt)
   for h in [.08]:
    r,Q,P=calc(a,dt,ms,h=h);grid.append(dict(tag=tag,**r))
    if dt in [-60,-40,0,60]:
     for i in range(len(a['ix'])):
      direct.append(dict(tag=tag,delta=dt,opening=h,ix=a['ix'][i],flip=a['flip'][i],**dict(zip('ABCD',P[:,i].reshape(4,16).sum(1))),**dict(zip(['x','y','z','rx100','ry100','rz100'],Q[:,i]))))
     for x,y in product([-5,5],[-15,15]):
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,offset=(x,y))[0]))
     for mu,jaw in product([-.2,.2],[-1,1]):
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,mu=mu,jaw=jaw)[0]))
     for kwargs in [dict(mult=3),dict(dec=.03),dict(k=10000)]:
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,**kwargs)[0]))
   if dt==-60:
    for h in [.075,.085,.09]:
     tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h)[0]))
  print(tag,len(grid),len(tilt),flush=True)
 wr('wide_grid',grid);wr('wide_challenge',tilt);wr('wide_reaction',direct)

