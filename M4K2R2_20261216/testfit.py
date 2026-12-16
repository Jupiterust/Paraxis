from design import *
from itertools import combinations
def items():
 return {k+j+str(i):fn(j,i) for j in 'CD' for i in [2,3] for k,fn in [('B',mkMaster),('A',mkSlave)]}
def trans(t,side):
 d={}
 for j in 'CD':
  for i in [2,3]:
   key=j+str(i);m=mnum(j,i)
   d['A'+key]=frameS(t,side,j,i);d['B'+key]=frameM(t,side,j,i)
   for q in range(4):d['M%d_%d'%(m,q)]=ms(t,side,m,phase[m],spin=(q==0))
 for k in fixed:d[k]=mim(t,side,k[0])
 return d
fixed={k:np.array(v).reshape(-1,3) for k,v in json.loads((P/'meshE.json').read_bytes()).items() if k[1]=='_'}
def scan(tag,sh):
 v={k:np.array(g.mesh(s)).reshape(-1,3) for k,s in sh.items()}
 mot=[np.load('part%d.npy'%q) for q in range(4)]
 v.update(fixed)
 w={k:fmodel(a) for k,a in v.items()}
 for i in range(1,5):
  for q,m in enumerate(mot):
   k='M%d_%d'%(i,q);w[k]=fmodel(m);v[k]=m
 rows=[];hits=set();close={};ext=[]
 for scene,t in scenes.items():
  for side in 'LR':
   d=trans(t,side)
   ob={k:obj(w[k],T) for k,T in d.items()}
   n=-rot(t,'Body.hip_reference')[:,2];O=frame(t,side)[0]
   for k,T in d.items():
    a=v[k]@(T[:3,:3].T@n)+(T[:3,3]-O)@n
    ext.append(dict(scene=scene,side=side,k=k,lo=a.min(),hi=a.max()))
   for a,b in combinations(d,2):
    if a not in sh and b not in sh and not (a.startswith('M') and b in fixed):continue
    if b in fixed and a.startswith('A') and b==a[1]+'_b'+a[2]:continue
    if a.startswith('M') and b in sh:a,b=b,a
    if a.startswith('B') and b=='M%d_0'%mnum(a[1],int(a[2])):continue
    r,p=gap(ob[a],ob[b]);T=d[a]
    rows.append(dict(scene=scene,side=side,a=a,b=b,gap=r))
    key=a,b
    if r<=0 and key not in hits:
     hits.add(key);z=fcl.CollisionResult();fcl.collide(ob[a],ob[b],fcl.CollisionRequest(num_max_contacts=500,enable_contact=True),z)
     pts=np.array([T[:3,:3].T@(c.pos-T[:3,3]) for c in z.contacts])
     print(scene,side,key,pts.min(0).round(2),pts.max(0).round(2),flush=True)
    if key not in close or close[key][0]>r:close[key]=(r,scene,side)
 print('hits',len(hits),len(rows),'bounds',min(r['lo'] for r in ext),max(r['hi'] for r in ext))
 print(sorted([(round(r,4),*k,n,s) for k,(r,n,s) in close.items() if r>0])[:18])
 save(tag+'.csv',rows);save(tag+'_ext.csv',ext)
if __name__=='__main__':scan('fit',items())
