from real import *
from functools import lru_cache
mot=[np.load('part%d.npy'%i) for i in range(4)]
def contacts():
 m=json.loads((P/'meshE.json').read_bytes())
 models={k:fmodel(v) for k,v in m.items()}
 for k in ['L1','L4','G2_L1','G2_L4']:models[k]=fmodel(meshes['L.'+k])
 return models
def piece(t,side,k):
 if 'L' in k:
  i=int(k[-1])
  if i in (2,3):return place(t,'D' if k.startswith('G2') else 'C',i,side)
  return xf(rot(t,side+'.'+k),1000*t[side+'.'+k][9:12])
 return mim(t,side,k[0])
def scan(body,ar,tset=tuple(scenes),sides='L',margin=6):
 out=[]
 for n in tset:
  t=scenes[n]
  for side in sides:
   for i in range(1,5):
    T=ms(t,side,i);iv=np.linalg.inv(T)
    for k,(v,pts) in ar.items():
     U=iv@piece(t,side,k)
     z=xyz(U,pts)
     if z[:,1].min()>margin or z[:,1].max()<-45.21-margin:continue
     if min(np.linalg.norm(z[:,[0,2]],axis=1))>65+margin and k not in ('G2_L1','G2_L4','L1','L4'):continue
     ob=obj(v,U)
     for p,a in body.items():
      d,pos=gap(ob,a)
      if d<=margin:out.append(dict(scene=n,side=side,i=i,k=k,p=p,d=d))
 return out
if __name__=='__main__':
 m=json.loads((P/'meshE.json').read_bytes())
 ar={k:(v,np.array(m[k]).reshape(-1,3) if k in m else meshes['L.'+k]) for k,v in contacts().items()}
 body={i:obj(fmodel(v),np.eye(4)) for i,v in enumerate(mot)}
 out=scan(body,ar,sides='L',margin=3)
 save('nom.csv',out)
 print(len(out),sum(r['d']<=0 for r in out))
 print(sorted(set((r['i'],r['k'],r['p']) for r in out if r['d']<=0)))
