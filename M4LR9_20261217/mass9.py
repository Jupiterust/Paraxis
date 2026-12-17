from pathlib import Path
import csv
def read(p):
 with open(str(p)+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def write(f,a):
 with open(f+'.csv','w',newline='')as o:
  w=csv.DictWriter(o,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
h=Path("E:/Paraxis/M4LR8_20261217")
old={x['id']:float(x['V'])for x in read(h/'L08P_E0')}
diff=dict(eye=0.,ring=0.,shoe=0.)
for r in read('L09Q_E0'):
 i=r['id'];v=float(r['V']);v0=old.get(i,0)
 if r['replacement']=='0':
  assert abs(v0-v)<1e-6;continue
 k='eye' if i in ('LAC2','RAC2')else 'shoe' if i.startswith(('key','shoe'))else 'ring'
 dm=(v-v0)*(.0027 if k=='eye'else .00785)
 assert abs(dm-float(r['change_g']))<1e-6
 diff[k]+=dm
hplus=4*sum(float(x['g'])for x in read('hub/J9H'))-sum(float(x['g'])for x in read('hub/J9'))
net=float(read(h/'budget')[4]['net']);d=sum(diff.values())
print(diff,d,hplus)
out=[]
for name,extra in [('L08P',0.),('eyeOnly',diff['eye']),('eyeDual',d-diff['shoe']),('L09Q',d),('HmassOnly',d+hplus)]:
 for board,c in [('stock',0),('L1R2',7.678102935354076)]:
  m=net+extra-c
  out.append(dict(name=name,board=board,change=extra-c,net=m,**{'m'+str(i):651.4067310517646-m-4*(i-210)for i in [210,220,230,250]}))
write('budget',out)
print(out[6])

