from src import *
out=[]
for name,t in scenes.items():
 parts={k:world(t,k) for k in roles}
 for side in 'LR':
  o,r,th=frame(t,side)
  for j,L,a,prefix in [('C',381.295426,0,''),('D',150,th,'G2_')]:
   c,h=np.cos(a),np.sin(a)
   R=r@np.array([[c,-h,0],[h,c,0],[0,0,1]])
   for k in roles:
    pts=(parts[k]-o)@R
    x=pts[:,0]
    own=k in (side+'.'+prefix+'L2',side+'.'+prefix+'L3')
    enter=np.count_nonzero((x>64)&(x<98)&(np.linalg.norm(pts[:,1:],axis=1)<7)&(np.linalg.norm(pts[:,1:],axis=1)>4))
    if own:
     # original inner bore has r about 3.06, hence use points on radial edges too
     tt=pts.reshape(-1,3,3)
     l=np.linalg.norm(tt[:,:,1:],axis=2)
     cuts=np.count_nonzero((l.min(1)<4)&(l.max(1)>7)&(tt[:,:,0].min(1)>64)&(tt[:,:,0].max(1)<98))
     assert cuts+enter>0
     gap=None
    else:
     cuts=0
     u=pts.reshape(-1,3,3);r1=u[:,:,0];yz=u[:,:,1:]
     z=np.maximum(64-r1.max(1),r1.min(1)-L)
     v=yz.sum(axis=1);v/=np.maximum(np.linalg.norm(v,axis=1)[:,None],1e-20)
     gap=np.maximum(z,np.einsum('ijk,ik->ij',yz,v).min(1)-12).min()
    out.append(dict(name=name,side=side,arm=j,target=k,own=own,inside=enter,edges=cuts,gap=gap))
save('clear.csv',out)
v=[r for r in out if not r['own']]
print(len(v),min(v,key=lambda r:r['gap']),sum(r['gap']<=0 for r in v))
print(sorted(set(r['target'] for r in v if r['gap']<=0)))
