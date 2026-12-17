from joint7 import *
import scipy.linalg as la
rows=[]
for tag in ['original','both','mu02','mu05','soft','round','P3']:
 a=np.load(tag+'.npz');w=a['w']
 for l in [1.,2.,4.,6.]:
  s=7-l/3
  M=np.stack([w[:,5],-w[:,4]],axis=1);force=w[:,1:3]
  r1=force/2-M/2/s;r2=force-r1
  assert abs((r2-r1)*s-M).max()<1e-8
  p=2*np.maximum(norm(r1),norm(r2))/14/l
  i,j=np.unravel_index(p.argmax(),p.shape)
  rows.append(dict(tag=tag,band=l,s=s,p=p.max(),motor=mot[i],mirror=a['flip'][j],ix=a['ix'][j],Qmax=(norm(r1)+norm(r2)).max()))
wr('edge',rows)
kt=rd('hub/kt')
assert abs(float(kt[0]['work'])-1000**2*28/(210000*np.pi*(7**4-4**4)/4))<1e-7
for x in kt[1:]:
 assert abs(float(x['peak_vm'])*np.pi*(13**4-8**4)/32/13/1000-float(x['vmK']))<1e-8
for part in ['AC2','AC3','BC2','BC3']:
 d=np.load('arm/loc'+part+'_2.4.npz')
 for tag in (['both','mu05'] if part[0]=='A'else ['round','round05']):
  a=np.load(tag+'.npz')
  v0=max(float(t['peak'])for t in rd('arm/pair')if t['tag']==tag and part in t['part'] and int(t['n'])==len(d['V']))
  peak=0.
  for j in [int(part[-1])-2,int(part[-1])+2]:
   for w in a['w'][j].T:
    Q=d['M']@w
    Q[:,:3]-=np.mean(Q[:,:3],axis=1)[:,None]
    S=1.5*((Q[:,:3]**2).sum(1)+2*(Q[:,3:]**2).sum(1))
    peak=max(peak,np.sqrt(S.max()))
  assert abs(v0-peak)<1e-6
  print(part,tag,peak)
for p in ('C2','C3'):
 d=lambda s:np.load('arm/'+s+p+'_2.4.npz')['H']
 print('compliance',p,la.eigvalsh(d('A'),d('')))
print('independent stress checks passed')
