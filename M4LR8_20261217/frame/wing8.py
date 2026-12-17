from math import *
from itertools import product
import csv
def wr(k,rows):
 with open(k+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(k):
 with open(k+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
fit=[]
for shaft,head,ear,shoe,key,groove in product((4.49,4.51),(4.49,4.51),(4.53,4.55),(4.565,4.575),(3.985,3.995),(3.89,3.91)):
 a=(ear-shaft)/2
 fit.append(dict(shaft=shaft,head=head,ear=ear,shoe=shoe,key=key,groove=groove,linked=int(shaft==head),radial=a,gapS=(shoe-head)/2-a,gapK=(key-groove)/2-a,overlap=head/2-(key-groove/2),backlever=shoe-head/2-groove/2))
wr('fit',fit)
for v in [1,0]:
 t=[r for r in fit if r['linked']==v]
 print(v,[(k,min(i[k]for i in t),max(i[k]for i in t))for k in ['gapS','gapK','overlap','backlever']])
data=[]
for s in ['../summary8','../summaryP']:
 p=read(s)
 for tag in sorted(set(i['tag']for i in p)):
  c=max([i for i in p if i['tag']==tag],key=lambda i:float(i['T']))
  T=float(c['T'])
  for style,R0,slot in [('old',2.2925,4),('new',2.2875,3.995)]:
   r=1.945;R=2.245;d=slot-r;L=2*R0-R-r
   for mode,n,b in [('pair',2,1.2),('one',1,1.2),('half',1,.6),('biased',1,.6)]:
    h=b/2
    def integ(y):return (y*sqrt(R*R-y*y)+R*R*asin(y/R))/2-d*y
    hi=h if mode!='biased'else sqrt(R*R-d*d)
    A=integ(hi)-integ(hi-b)
    t=.675
    vm=T/n*hypot(6*L/(b*t*t),sqrt(3)*1.5/(b*t))
    # Worst-case contact on top of unsupported land, much more severe than distributed loading
    backarm=4.55/2+(4.55-4.49)/2-R
    zs=.24+(.015 if style=='new' else 0)
    vmS=T/n*hypot(6*backarm/(b*zs*zs),sqrt(3)*1.5/(b*zs))
    data.append(dict(tag=tag,pose=c['pose'],flip=c['flip'],style=style,T=T,mode=mode,arm=L,b=b,vm=vm,p=T/n/A,As=A,backarm=backarm,backvm=vmS))
wr('wing',data)
for r in data:
 if r['tag']=='PN':print(r)
print('T max',max(data,key=lambda i:i['T']))
