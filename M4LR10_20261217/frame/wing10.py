from support import *
from math import *
def read(s):return list(csv.DictReader(open(s+'.csv',encoding='utf-8-sig')))
rows=read('../summary10')
fit=[]
for shaft,head,ear,shoe,key,groove in product((4.49,4.51),(4.49,4.51),(4.53,4.55),(4.575,4.585),(3.985,3.995),(3.89,3.91)):
 a=(ear-shaft)/2
 fit.append(dict(shaft=shaft,head=head,ear=ear,shoe=shoe,key=key,groove=groove,linked=int(shaft==head),radial=a,gapS=(shoe-head)/2-a,gapK=(key-groove)/2-a,overlap=head/2-(key-groove/2),backlever=2.385+(shoe-head)/2-groove/2,land=2.375-ear/2-a-(shoe-head)/2))
wr('fit',fit)
print([(k,min(i[k]for i in fit),max(i[k]for i in fit))for k in ['gapS','gapK','overlap','backlever','land']])
allcases=[]
for tag in sorted({r['tag'] for r in rows}):
 c=max([r for r in rows if r['tag']==tag],key=lambda q:float(q['T']))
 T=float(c['T'])
 print(tag,c['pose'],c['flip'],T)
 r=1.945;R=2.245;d=3.995-r;t=.675
 for style,s,S,outer in [('R8',2.2875,2.2875,2.955),('R9',2.2925,2.385,3.075),('R10',2.2925,2.385,3.075)]:
  t=.875 if style=='R10' else .675
  L=S+(s-R)-r
  for mode,n,b in [('pair',2,1.2),('one',1,1.2),('spread',1,1.5),('half',1,.6),('biased',1,.6)]:
   h=b/2
   def integ(y):return (y*sqrt(R*R-y*y)+R*R*asin(y/R))/2-d*y
   hi=h if mode!='biased'else sqrt(R*R-d*d)
   A=integ(hi)-integ(hi-b)
   vm=T/n*hypot(6*L/(b*t*t),sqrt(3)*1.5/(b*t))
   # nominal compliance screen for gap bottoming with assumed modulus only
   E=200000;G=E/2.6
   v=T/n*(4*L**3/(E*b*t**3)+1.2*L/(G*b*t))
   Ftip=T/n
   back=outer-S
   allcases.append(dict(tag=tag,pose=c['pose'],flip=c['flip'],style=style,t=t,T=T,mode=mode,arm=L,b=b,vm=vm,p=Ftip/A,As=A,v=v,band=back,pad_nom=Ftip/b/back,pad_quarter=4*Ftip/b/back))
wr('wing',allcases)
for a in allcases:
 if a['tag']=='RN' and (a['mode']=='one' or a['style']=='R10'):print(a)

