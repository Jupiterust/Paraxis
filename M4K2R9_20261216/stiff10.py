
from core10 import *
import kernel10 as h
a=lambda d,r=0:math.pi*(d*d-r*r)/4
def stiffness(row,E=210000):
 frac=np.array(list(map(float,row['w'].split())))
 d=4.6 if row['name']=='base' else 5
 s=frac.cumsum()[:-1]
 k=float(row['k']);L=6 if d<5 else 7.5
 # severe case: first tooth at mouth +1+0.25, last at first + 0.5(n−1)
 l1=34-L+1.25;l2=35-l1-.5*len(s)
 assert min(l1,l2)>0
 b=(sum(frac**2)/k+.5/E*sum((1-s)**2/a(2.38)+s**2/a(d,3)))
 # free screw span: 3 smooth vs all reduced; sleeve neck approximated by tail
 return b,l1,l2
chain=readcsv(k9/'chain.csv')
rows=[]
for r in [r for r in readcsv('thread/teeth.csv') if r['mode']=='hot' and r['trial']=='harsh']:
 c,l1,l2=stiffness(r)
 tail=4.6 if r['name']=='base' else 5.
 for dia in [2.38,3]:
  h.kb=1/(c+(l1/a(dia)+l2/a(tail,3))/210000)
  unit=.001/(1/h.kb+1/h.km)
  low=(1200+unit*21.55)/.95;high=1.05*low+unit*11.55
  for P0 in [1200,high]:
   vals=[h.solve_part(j,chain[j],12,P0,ecc)for j in (392,398,401,408,414)for ecc in (0,1,-1)]
   rows.append(dict(name=r['name'],k=r['k'],dia=dia,l1=l1,l2=l2,thread_flex=c,kb=h.kb,rate=unit,target=low,P=P0,peak=max(x['bolt']for x in vals),pmax=max(x['pmax']for x in vals),edge=min(x['edge']for x in vals),res=max(x['res']for x in vals)))
  print(r['name'],r['k'],dia,*(round(x,2)for x in [h.kb,low,high,rows[-1]['peak'],rows[-1]['pmax'],rows[-2]['edge']]),flush=True)
out10('stiff.csv',rows)


