from couple10 import *
from pathlib import Path
import hashlib
check=[]
for tag,o in options.items():
 z=np.load(tag+'.npz')
 t=rd('summary10')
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
wr('section10',check)
