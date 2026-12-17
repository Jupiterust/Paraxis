import numpy as np
import joint7 as j
from solve11 import select,p
import skfem as sk
data=np.load('map.npz');m=np.load('mesh.npz');v=np.load('normal.npz')
errs=[]
for i,(r,w) in enumerate(select()):
 t=np.load(p/(r['tag']+'.npz')); k=4 if r['motor']=='R1' else 0; ix=int(r['ix']);mir=int(r['mirror'])
 l=np.flatnonzero((t['ix']==ix)&(t['flip']==mir))[0]
 pose=next(key for key,a,b in j.poses if a<=ix<b)
 R=j.trans(pose,mir)[k,:3,:3]
 origin=np.array([0.,125. if k else -125.,0.])+89*R[0]
 f=t['f'][6*k:6*k+6,l]
 wc=np.r_[R@f[:3],R@(f[3:]+np.cross(j.P[k]-origin,f[:3]))]
 errs.append(max(abs(wc-w).max(),abs(data['w'][7*i:7*i+7]-wc).max()))
print('wrench error',max(errs))
assert max(errs)<1e-7
F=data['F'];P=v['P'];n=v['n'];A=v['A']
assert np.all(P[:,1:]*n[:,1:]>=0)
vec=F[:,:,None]*n+(data['w'][:,[0,3]]@m['wrhs'].T).reshape(105,-1,3)
result=np.hstack([vec.sum(1),np.cross(P,vec).sum(1)])
print('net error',abs(result-data['w']).max(),'area', np.sum(A),'extent',np.min(P[:,0]),np.max(P[:,0]),'radius',np.min(np.linalg.norm(P[:,1:],axis=1)),np.max(np.linalg.norm(P[:,1:],axis=1)))
assert abs(result-data['w']).max()<1e-6
b=sk.Basis(sk.MeshTet(m['points'],m['t']),sk.ElementVector(sk.ElementTetP2()), intorder=2)
e=np.max(abs(b.doflocs[:,m['nodes'][:,0]].T-[89,0,0]-P))
print('position error',e)
assert e<1e-8
