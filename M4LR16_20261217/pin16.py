from beam16 import *
from itertools import product
def local(k):return list(csv.DictReader(Path(k+'.csv').open(encoding='utf-8-sig')))
rows=[];impact=[];tr=[]
for label,r in [('P',5.20),('T',5.17),('G',5.16)]:
 for K,tilt in product([10000.,50000.,200000.],[0.,.001,.004,-.004]):
  tt=[];s=solve(bore=r,K=K,tilt=tilt,trace=tt)
  rows.append(dict(label=label,**s))
  tr.extend(dict(label=label,**x) for x in tt)
  if tilt:continue
  k=F/(s['withdraw']-.035)
  for gap in [.035,.075,.15]:
   for typ in (['T','S','K4','K6']if label=='T'and gap==.035 else ['T']):
    for frac in ([0,.01,.05]if label=='T'and gap==.035 else [0]):
     c=next(t for t in local('cal')if t['label']==typ and t['side']=='R'and t['P0']=='2500'and float(t['edge'])==0 and float(t['lead'])==0)
     U=.5*2500*float(c['delta'])
     Q=F+sqrt(F*F+2*k*(gap*F+U*frac))
     q=solve(bore=r,K=K,P=Q)
     err=q['U']-F*(gap+q['withdraw']-.035)-frac*U
     assert abs(err)<1e-6
     v=next(x for x in local('wall')if x['tag']==label and x['tail']=='0'and x['n']=='84'and x['sign']=='-1'and x['expo']=='1') if label!='G'else None
     impact.append(dict(label=label,kind=typ,gap=gap,frac=frac,stored=U,err=err,headStress=float(v['wallMax'])*q['capL']/100 if v else None,**q))
write('pin',rows);write('shock',impact);write('zones',tr)
for a in rows+impact:
 if a['K']==50000 and a['tilt']==0 and (a.get('frac',0)!=.01):
  print(a['label'],a.get('kind','stat'),a.get('gap',0),a.get('frac',0),*[round(a[x],2)for x in ['P','bend','pC']],round(a.get('headStress',0)or 0,2))

