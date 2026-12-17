import csv
def read(f):
 return [dict(tag=r.pop('tag'),**{k:float(v)for k,v in r.items()}) for r in csv.DictReader(open(f+'.csv'))]
a=read('grid');b=read('challenge')
for x in [a,b]:
 print(len(x),sum(q['fails'] for q in x))
def stats(r):
 print('count',len(r),*(int(sum(q[k] for q in r))for k in ['three','four','fails']), 'min',*[round(min(q[k]for q in r),6)for k in ['Amin','Bmin','Cmin','Dmin','Czmin','Dzmin','init','fixed','free']],'max',*[round(max(q[k]for q in r),6)for k in ['Amax','Bmax','Cmax','Dmax','peak','drop','normalFree','axial']],max(q['err']for q in r))
for d in range(-60,-19):
 r=[q for q in a if q['opening']==0 and q['delta']==d]
 print(d,*(int(sum(q[k]for q in r))for k in ['C0','D0','three','four']))
for h in [0,.06]:
 print('nom',h)
 stats([q for q in a if q['opening']==h])
 for d in [-60,-40,0,60]:stats([q for q in a if q['opening']==h and q['delta']==d])
 print('ecc,mu,others')
 for test in [lambda q:q['dx'],lambda q:q['mu'],lambda q:q['mult']!=1 or q['deduct']>0 or q['k']!=1000]:
  stats([q for q in b if q['opening']==h and test(q)])
for h in [.04,.045,.05,.055,.065,.07]:
 print(h);stats([q for q in b if q['opening']==h])

