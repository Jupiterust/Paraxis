from pathlib import Path
import csv
p=Path('E:/Paraxis/M4LR10_20261217');p8=p.parent/'M4LR8_20261217'
def rd(n):return list(csv.DictReader(open(str(n)+'.csv',encoding='utf-8-sig')))
def data(f):return {r['id']:float(r['V'])for r in rd(f)}
def base(p,name):return float(next(x for x in rd(p/'budget')if x['name']==name and x['board']=='stock')['net'])
def total(f):return sum(data(f).values())*.00785
L8=base(p8,'L08P');L10=base(p,'L10R')
r=data(p8/'L08P_E0');s=data(p/'L10R_E0');q=data('L11M_E0')
R5=L8+sum((s[k]-r[k])*.0027 for k in ['LAC2','RAC2'])
ch=sum(s[k]for k in data('frame/retain'))*.00785
links=[k for k in s if k.endswith(('_half1','_half2','_b2','_b3','_thrust','_thrust2'))];assert len(links)==24
beam=total('frame/retain')-ch
j=total('hub/J11')-sum(s[k] for k in links)*.00785
model=L10+j+beam
assert abs(model-L10-(sum(q.values())-sum(s.values()))*.00785)<1e-6
removed=sum(float(row['g'])for row in rd('nutRemoved'))
armN=L10+total('J11N')-removed
armP=armN+total('J11P')-sum(v for k,v in data('J11N').items()if k.endswith(('_nut','_lock')))*.00785
rows=[]
for name,m in [('L08P',L8),('L08P+R5',R5),('L10R',L10),('L11M',model),('L11M_S',model+total('hub/J11S')-total('hub/J11')),('L10R_N',armN),('L10R_P',armP)]:
 rows.append(dict(name=name,net=m,vsL08P=m-L8,vsL10R=m-L10,**{f'm{i}':651.4067310517646-m-4*(i-210)for i in [210,220,230,250]}))
print('ring delta',j,'frame delta',beam)
with open('budget.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

