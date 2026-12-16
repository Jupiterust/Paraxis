from pathlib import Path
import sys
p=Path(__file__).resolve().parent
u=Path('E:/Paraxis/M4K2_20261216')
sys.path.insert(0,str(u))
from armE import *
from functools import lru_cache
def axis1(k,t,i,side):
 a=rot(t,name(k,i,side))@rot(ref,name(k,i)).T@basis(ref,'L',k)[:3,:3]@axis(k,i)[0]
 return np.array([a,basis(t,side,k)[:3,3]])
@lru_cache(None)
def geo(l,r):
 return fmodel(g.mesh(g.cyl(r,0,l)))
def put(filename,rows):
 with (p/filename).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
def scan(c,d,S,w,r):
 rows=[]
 mod={k:fmodel(meshes[k]) for k in roles}
 for n,t in scenes.items():
  cur={k:obj(v,xf(rot(t,k),1000*t[k][9:12])) for k,v in mod.items()}
  cand={}
  for side in 'LR':
   for j in 'CD':
    for i in (2,3):
     v,o=axis1(j,t,i,side)
     b=unit(np.cross(v,[0,0,1]));R=np.array([b,np.cross(v,b),v]).T
     q=(c if j=='C' else d)-w/2-2
     cand[name(j,i,side)]=obj(geo(S+w*2+4.4,r),xf(R,o+q*v))
  for k,a in cand.items():
   for key,b in [*cur.items(),*((l,r) for l,r in cand.items() if l>k)]:
    if key==k or key==k[:-1]+('1' if k[-1]=='2' else '4'):continue
    dg,x=gap(a,b)
    rows.append(dict(c=c,d=d,S=S,w=w,r=r,scene=n,k=k,key=key,mm=dg,other='new' if key in cand and b==cand[key] else 'old'))
 return rows
if __name__=='__main__':
 out=[]
 for args in [(81,88,20,6,9),(84,92,20,6,9),(81,88,16,5,8)]:
  r=scan(*args)
  print(args)
  for t in ['L.L2','L.G2_L2']:
   q=[z for z in r if z['k']==t];print(min(q,key=lambda z:z['mm']),sorted(set((z['key'],z['other']) for z in q if z['mm']<1)))
  out+=r
 put('envelope.csv',out)
