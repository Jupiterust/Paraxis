from merge import *
from fitL import coll,service,model
if __name__=='__main__':
 f=dict(zip([r['key']for r in readcsv('massH.csv')],get('L02H.step'),strict=True));f.update(washer())
 fs={k:g.compound([v]+[z for p,z in f.items() if '_'+k[-2:]+'_' in p]) if k.startswith('seat')else v for k,v in f.items() if '_' not in k}
 service(fs);coll(fs,sims())
 out=[]
 for k in A:
  for i in [14,*range(16,22)]:
   q=g.tx(local[i],A[k])
   out.append(dict(key=k,i=i,V=common6(q,fs['seat'+k])))
 out10('against.csv',out);print(max(out,key=lambda q:q['V']))

