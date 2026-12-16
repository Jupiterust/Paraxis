from makeL import *
import csv
def model(x):return fmodel(np.array(g.mesh(x)).reshape(-1,3))
def coll(f,a):
 keys=list(f);fm={n:model(s)for n,s in f.items()};I=np.eye(4)
 ptsf={n:np.array(g.mesh(s)).reshape(-1,3) for n,s in f.items()}
 b={n:model(s) for n,s in a.items()}
 probes={n:np.array(g.mesh(s)).reshape(-1,3)for n,s in a.items()}
 d={n:obj(o,I)for n,o in fm.items()}
 rows=[]
 for name,t in scenes.items():
  for side in 'LR':
   for k,M in poses(t,side,a).items():
    if k[0]=='R':continue
    if name!='E0' and (k[0]=='W' or k.startswith('M') and k[-1]!='0'):continue
    other=obj(b[k],M)
    w=pts(probes[k],M);m=w.min(0);p=w.max(0)
    for n,x in ptsf.items():
     if n.startswith('seat'+side)and k.startswith('M'+n[-1]+'_') and k[-1]=='1':continue
     sep=max((x.min(0)-p).max(),(m-x.max(0)).max())
     r=gap(d[n],other)[0] if sep<7 else sep
     rows.append(dict(scene=name,host=side+k,member=n,method='mesh' if sep<7 else 'box',d=r))
 out10('fit.csv',rows)
 print(len(rows),sum(v['method']=='mesh'for v in rows),sorted(rows,key=lambda r:r['d'])[:4],flush=True)
 for n in keys:print(n,min((r for r in rows if n==r['member']),key=lambda r:r['d']),flush=True)
def service(f):
 import sys
 sys.path.insert(0,str(base/'service'))
 # independently build direct radial sweep
 c,s=cos(radians(20)),sin(radians(20))
 V=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
 probes=[g.tx(g.union(g.block(26.6,-51.2,-5.8,9+l,2.9+d,11.6),g.block(35,-50.9,-2,27+l,2.3+d,4)),V)for d,l in [(3,0),(0,45)]]
 fm={n:obj(model(q),np.eye(4))for n,q in f.items()}
 rows=[]
 for k,t in A.items():
  for i,v in enumerate(probes):
   w=obj(model(v),t)
   for n,q in fm.items():rows.append(dict(motor=k,step=i,member=n,d=gap(q,w)[0]))
 out10('loom.csv',rows)
 print('loom',min(rows,key=lambda x:x['d']),flush=True)
if __name__=='__main__':
 f=dict(zip([x['id']for x in readcsv('frame.csv')],get('L01_frame.step'),strict=True))
 service(f);coll(f,sims())
 out=[]
 for n,q in f.items():
  for k,v in f.items():
   if n<=k:continue
   r=g.dist(q,v)
   out.append(dict(n=n,k=k,d=r,hit=common6(q,v) if r<1e-5 else 0))
 out10('inside.csv',out)
 print('inside',len(out),sum(r['d']<1e-5 for r in out),max(v['hit'] for v in out),flush=True)
