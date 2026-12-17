from sources import *
import itertools
def native(k):return k[1:]if k[1:4]=='low'else k
def poses():
 return {s:{k:np.array(z)for k,z in y['T'].items()}for s,y in json.loads(Path('poses.json').read_text()).items()}
def scan():
 v=dict(np.load('meshes.npz'));models={};rows=[];seen={};zs=[];closest=[]
 for s,m in poses().items():
  keys=list(m); n=len(m);assert n==801
  c=np.array(json.loads(Path('poses.json').read_text())[s]['world'])
  bb=[];o={}
  for k,T in m.items():
   p=pts(v[native(k)],T);bb.append([p.min(0),p.max(0)])
   zs.append(dict(scene=s,id=k,low=(p@c[2,:3]).min()+c[2,3]))
  def O(k):
   a=native(k)
   if a not in models:models[a]=fmodel(v[a])
   if k not in o:o[k]=obj(models[a],m[k])
   return o[k]
  z=np.array(bb)
  d=(z[:,None,0]-z[None,:,1]).max(2)
  x=np.maximum(d,d.T)
  for i,j in zip(*np.where(np.triu(x<=1,1))):
   a,b=keys[i],keys[j]
   rel=np.linalg.inv(m[a])@m[b]
   key=(native(a),native(b),np.round(rel,6).tobytes().hex() if False else tuple(rel.round(6).flat))
   if key not in seen:seen[key]=(len(seen),gap(O(a),O(b))[0])
   uid,dist=seen[key]
   rows.append(dict(scene=s,a=a,b=b,aabb=x[i,j],mesh_mm=dist,uid=uid,interface='mixed'if (native(a)!=a)!=(native(b)!=b)else ('lower' if native(a)!=a else 'upper')))
  print(s,len(rows),len(seen),flush=True)
 dump('near',rows);dump('ground',zs)
 print('counts',len({r['uid']for r in rows if r['aabb']<.01}),len({r['uid']for r in rows if r['mesh_mm']<.16}))
if __name__=='__main__':scan()

