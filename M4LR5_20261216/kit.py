from seat5 import *
from fitL import coll,service
from itertools import combinations
def base5(tag='V'):
 f={r['id']:v for r,v in zip(readcsv(C/'readI.csv'),get(C/'L03I.step'),strict=True)if not r['id'].startswith(('clip','washer'))}
 for k in A:
  if k[1] in tag or tag=='V' and k[1] in '34':
   f['seat'+k]=g.tx(get('Vseat'+k[1]+'.step')[0],xf(np.eye(3),[0,0 if k[0]=='L' else 250,0]))
 f.update({r['id']:v for r,v in zip(readcsv('lock/retain.csv'),get('lock/retain.step'),strict=True)})
 return f
def tray5():return {'bay_'+r['id']:v for r,v in zip(readcsv('tray/lock.csv'),get('tray/lock.step'),strict=True)}
def check(f):
 fs={k:g.compound([v]+[z for p,z in f.items() if '_'+k[-2:]+'_' in p]) if k.startswith('seat')else v for k,v in f.items() if '_' not in k}
 service(fs);coll(fs,sims())
 out=[]
 for k in A:
  for i in [14,*range(16,22)]:
   q=g.tx(local[i],A[k])
   out.append(dict(key=k,i=i,V=common6(q,fs['seat'+k])))
 out10('against.csv',out);print(max(out,key=lambda q:q['V']),flush=True)
 d={**f,**tray5()};aa={k:np.array(g.box(q)).reshape(2,3) for k,q in d.items()};out=[]
 for j,k in combinations(d,2):
  r=max(max(aa[j][0]-aa[k][1]),max(aa[k][0]-aa[j][1]))
  if r<=1e-5:out.append(dict(a=j,b=k,hit=common6(d[j],d[k])))
 out10('touch.csv',out);print(len(out),max(out,key=lambda t:t['hit']),flush=True)
if __name__=='__main__':check(base5())

