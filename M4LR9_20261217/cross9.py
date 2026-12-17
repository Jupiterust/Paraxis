from couple9 import *
import scipy.linalg as la
from pathlib import Path
import hashlib
rows=[]
for kind in ('P','Q'):
 d=np.load(folder(kind)/'arm'/('eye'+kind+'C2_2.4.npz'))
 M=d['M'];V=d['V'];C=d['C']
 for tag in options:
  a=np.load(tag+'.npz')
  W=np.hstack([a['w'][j]for j in [0,4]])
  Q=np.einsum('ijk,kl->ijl',M,W,optimize=True)
  Q[:,:3]-=Q[:,:3].mean(1,keepdims=True)
  vm=np.sqrt(1.5*(np.sum(Q[:,:3]**2,1)+2*np.sum(Q[:,3:]**2,1)))
  env=vm.max(1)
  t,j=np.unravel_index(vm.argmax(),vm.shape)
  order=np.argsort(env)
  rows.append(dict(arm=kind,tag=tag,mesh=len(V),peak=vm.max(),eye=env[C[:,1]<17].max(),fork=env[C[:,1]>44].max(),x=C[t,0],y=C[t,1],z=C[t,2],motor=['L1','R1'][j//104],ix=a['ix'][j%104],mirror=a['flip'][j%104],p99=env[order[np.searchsorted(np.cumsum(V[order]),V.sum()*.99)]]))
  if kind=='P' and tag in ('PN','PS'):assert abs(vm.max()-next(float(t['peak'])for t in rd(str(G8/'arm/eye')) if t['tag']==tag))<1e-7
wr('cross',rows)
for r in rows:print(r['arm'],r['tag'],*[round(r[k],2)for k in ('eye','fork','p99')])
print('same grid QC2 and PC2 checks')
# sensitivity of the assembled response to eye refinement
old=matrix
import couple9
import inspect
store0=[]
for tag in options:
 name=options[tag].get('arm','Q')+'C2'
 h=np.load(folder(name)/'arm'/('eye'+name+'_2.4.npz'))['H']
 couple9.matrix=lambda q:h if q==name else old(q)
 ref=np.load(tag+'.npz')
 for pose,i,j in poses:
  for mir in (0,1):
   ids=(ref['ix']>=i)&(ref['ix']<j)&(ref['flip']==mir)
   y,a,S=case(pose,mir,**options[tag])
   store0.append(dict(tag=tag,pose=pose,mirror=mir,E=y['E'],hit=y['hit'],dE=norm(a['tip']-ref['tip'][...,ids]).max(),dF=norm((a['f']-ref['f'][...,ids]).reshape(8,6,-1)[:,:3]).max(),spare=y['spare']))
couple9.matrix=old
wr('feedback',store0)
print('feedback',max(x['dE']for x in store0),max(x['dF']for x in store0))
