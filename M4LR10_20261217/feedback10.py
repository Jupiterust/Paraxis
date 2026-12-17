from couple10 import *
import couple10
rows=[]
for tag in ('QN','QS','RN','RS','RF','RE','Rsmall','Rfit','edge41'):
 old=np.load(tag+'.npz')
 name=options[tag].get('arm','R')+'C2'
 d=np.load(folder(name)/'arm'/('fine'+name+'_2.4.npz'))
 couple10.matrix=lambda q:d['H'] if q==name else matrix(q)
 M,C=d['M'],d['C']
 for pose,i,j in poses:
  for mir in (0,1):
   ids=(old['ix']>=i)&(old['ix']<j)&(old['flip']==mir)
   y,a,S=case(pose,mir,**options[tag])
   W=np.hstack([a['w'][k]for k in (0,4)])
   peak=np.zeros(len(C))
   for idx in range(0,W.shape[1],8):
    t=M@W[:,idx:idx+8]
    t[:,:3]-=t[:,:3].mean(axis=1,keepdims=True)
    peak=np.maximum(peak,np.sqrt(1.5*((t[:,:3]**2).sum(1)+2*(t[:,3:]**2).sum(1))).max(1))
   rows.append(dict(tag=tag,pose=pose,mirror=mir,E=y['E'],hit=y['hit'],spare=y['spare'],pressure=y['pressure'],dE=norm(a['tip']-old['tip'][...,ids]).max(),dF=norm((a['f']-old['f'][...,ids]).reshape(8,6,-1)[:,:3]).max(),peak=peak.max(),eye=peak[C[:,1]<17].max(),mid=peak[(C[:,1]>=17)&(C[:,1]<44)].max(),fork=peak[C[:,1]>=44].max()))
 print(tag,*(round(max(r[k]for r in rows[-6:]),5)for k in ['peak','eye','mid','fork','E','dE','dF']),sum(r['hit']for r in rows[-6:]),flush=True)
wr('feedback',rows)
