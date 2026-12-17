from couple8 import *
from pathlib import Path
import hashlib
check=[]
for tag,o in {**options,**optionsP}.items():
 z=np.load(tag+'.npz')
 t=rd('summaryP' if tag in optionsP else 'summary8')
 w=z['w']
 faces=[(80.58,81.97),(80.03,81.42)] if o.get('free')!=.3 else [(80.75,81.97),(80.48,81.70)]
 for i in range(4):
  x=w[2*i+1]
  for s in faces[i//2]:
   M=x[3:]+np.cross([73-s,0,0],x[:3].T).T
   V=np.linalg.norm(x[1:3],axis=0);b=np.linalg.norm(M[1:],axis=0)/(np.pi*(6.5**4-4**4)/4/6.5)
   ax=np.maximum(abs(x[0]),abs(w[2*i,0]+x[0]))
   vm=np.hypot(b+ax/(np.pi*26.25),np.sqrt(12)*V/(np.pi*26.25))
   check.append(dict(tag=tag,station=stations[i],s=s,nom=vm.max(),bend=b.max(),ix=z['ix'][vm.argmax()],mirror=z['flip'][vm.argmax()]))
 assert abs(max(r['nom']for r in check[-8:])-max(float(r['groove']) for r in t if r['tag']==tag))<1e-6
wr('section8',check)
# direct same-motor contact and wing check
for r in rd('frame/wing'):
 if r['tag']!='PN' or r['style']!='new':continue
 T=float(r['T']);b=float(r['b']);n=2 if r['mode']=='pair' else 1
 R=2.245;d=2.05;hi=np.sqrt(R**2-d**2)if r['mode']=='biased'else b/2
 q=np.linspace(hi-b,hi,4097)
 p=T/n/np.trapezoid(np.sqrt(R**2-q**2)-d,q)
 vm=T/n/b/.675*np.sqrt((6*.385/.675)**2+6.75)
 assert abs(vm-float(r['vm']))<1e-6 and abs(p-float(r['p']))<.001
t=rd('frame/loaded_fast')
for dt in [-60,0,60]:
 a=[r for r in t if int(r['dt'])==dt and float(r['k'])==1000 and float(r['mult'])==1 and float(r['deduct'])==0]
 assert len(a)==416
 print(dt,[sum(float(r[k])<1e-8 for r in a)for k in 'ABCD'],max(float(r['peak'])for r in a))
for r in t:
 assert abs(sum(float(r[k])for k in 'ABCD')-float(r['N']))<1e-6 and abs(float(r['penetration'])-float(r['peak'])/int(r['k']))<1e-7
 assert float(r['balance'])<1e-8
print('checks passed')
for key in ('P_smallSoft','PN','PS','PF','PE'):
 g=np.load(key+'.npz')
 for k in ['L','R']:
  ix=(g['flip']==int(k=='R'))
  j=np.argmax(norm(g['tip'][:, :, ix]).max(0))
  print(key,k,g['ix'][ix][j],norm(g['tip'][:,:,ix]).max(),np.min(g['spare'][:,ix]))
print('mass checked',sum(float(r['net_g'])for r in rd('hub/J8')))
for k in ('LC','LD','RC','RD'):
 a=[x for x in rd('hub/ring8')if x['name']==k]
 print(k,max(float(x['ring'])for x in a),max(float(x['washer'])for x in a))
for r in rd('hub/band'):
 assert abs(float(r['sigma'])-63000*(1/float(r['freeR'])-1/float(r['R'])))<1e-6
