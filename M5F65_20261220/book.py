from physics import *
import re
from collections import Counter
out=[];stats=[]
for d in ['align','joint','center']:
 path=Path(d);c1=Counter(tuple(z) for z in csv.reader(open(path/'poses.csv')))
 ret0={(z[0],z[1]):(int(z[2]),float(z[3]),int(z[4]),f.name)for f in path.glob('calls*.csv')for z in csv.reader(open(f))}
 assert len(ret0)==sum(sum(1 for _ in open(f))for f in path.glob('calls*.csv'))
 assert set(ret0)<=set(c1) and max(c1.values())==1
 items=[]
 for (l,t) in c1:
  entry='elastic';dx='';e='';fail=0
  if (l,t)in ret0:
   dx,e,fail,f=ret0[l,t]
   assert (path/l/(t+'.npz')).is_file()==(fail==0)
  elif l=='T':
   entry='tangent';f=f'T{t}.npy';assert(path/f).exists()
  else:
   fail=1;entry='abort';flag='START '+t
   if l in ['D07','F16']:flag+=' '+str(int(l[1:]));l0=l[0]
   else:l0=l
   hit=[]
   for logfile in path.glob(l0+'_*.log'):
    for segment in logfile.read_text(errors='replace').split('START ')[1:]:
     if 'START '+segment.splitlines()[0].strip()==flag:hit.append((logfile.name,len(re.findall('^dx ',segment,re.M))))
   assert len(hit)==1,(l,t,hit)
   f,dx=hit[0]
  items.append(dict(folder=d,label=l,id=t,category=entry,record=f,steps=dx,error=e,failed=fail))
 out+=items
 stats.append(dict(folder=d,elastic=sum(r['category']!='tangent'for r in items),steps=sum(r['steps']for r in items if r['category']=='elastic'),abort_dx=sum(r['steps']for r in items if r['category']=='abort'),failed=sum(r['failed'] for r in items),aborted=sum(r['category']=='abort'for r in items),poses=len(items),tangent=sum(r['category']=='tangent'for r in items)))
save('meter.csv',stats);save('calls65.csv',out);print(stats)
print(Counter((v['label'],v['category'])for v in out if v['failed']))
print('missing static',[(i,r['tick'])for i,r in enumerate(rows('joint/plan.csv')[:221])if not any(Path(f'joint/{l}/{i}.npz').exists()for l in ['stat','B','C','G'])])
