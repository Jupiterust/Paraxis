import math,csv
def read(k):
 with open(k+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
w=read('sweep');b=read('bounds');c=read('clock');f=read('flex')
print(len(w),len(b),len(c),len(f))
for k in ['LC','LD','RC','RD']:
 for case in ('ringFeed','ringSeat','ringClose','tips','arm5'):
  rows=[t for t in w if t['k']==k and t['case']==case and t['sign']=='1']
  assert rows and all(float(t['v'])<=1e-6 for t in rows)
  bb=[t for t in rows if not t['i'].startswith(k+'_')]
  print(k,case,'external',min([1.5]+[float(t['gap'])for t in bb]))
for r in b:
 t=[x for x in w if all(x[i]==r[i] for i in ('k','sign','case'))]
 assert len(t)==int(r['count']) and abs(float(r['minGap'])-min([1.5]+[float(x['gap'])for x in t]))<1e-8
 assert r['block']=='|'.join(x['i']for x in t if float(x['v'])>1e-6)
for deg in [0,3,5]:
 print('channel',deg,min(float(t['bound']) for t in c if float(t['deg'])==deg))
for L in [55,160,200]:
 for eta in [1,.4]:
  t=next(x for x in f if x['axis']=='arm'and float(x['L'])==L and float(x['fraction'])==eta and x['P']=='1')
  print(L,eta,'N at 6 um',.006/float(t['bend']))

