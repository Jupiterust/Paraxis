from support import *
from math import *
def rd(s):return list(csv.DictReader(open(s+'.csv',encoding='utf-8-sig')))
raw=rd('wing');T=next(float(q['T'])for q in raw if q['style']=='R10'and q['tag']=='RN')
old=next(float(q['vm'])for q in raw if q['style']=='R8'and q['tag']=='RN'and q['mode']=='one')
out=[]
for a,b in product([0,.045,.09,.2,.231,.345,.69],[.6,1.2,1.5]):
 t=.875
 vm=T/b*hypot(6*(.4875+a)/t**2,sqrt(6.75)/t)
 out.append(dict(a=a,b=b,vm=vm,ratio=vm/old,limit=t*t/6*sqrt((old*b/T)**2-6.75/t**2)-.4875))
wr('offset',out)
for r in out:
 if r['b']==1.2:print(r)
out=[]
for shoes,land,pos,groove,width,key in product([.24,.26],[.010,.020],[.005,.015],[.260,.280],[.91,.93],[.875,.885]):
 # Both pin grooves require one height. Assume same bounded face error under the indicated flat tolerances.
 out.append(dict(shoe=shoes,land=land,plane=pos,lo=groove,w=width,t=key,nom=groove+width-key-max(groove,shoes+land),common=min(.260+.91-key,groove+width-key)-max(.280,groove,shoes+land+pos)))
wr('axial',out)
for a in (.005,.015):print(a,min(r['common']for r in out if r['plane']==a))
r=rd('retain')
for kind in ['key','shoe','pin']:print(kind,sum(float(x['g'])for x in r if x['id'].startswith(kind)))
u=rd('cycle')
for h in (0,.07,.08):
 a=[x for x in u if float(x['opening'])==h]
 print(h, max(float(x['drop'])for x in a if x['delta']=='-60'),sum(int(x['rows'])for x in a))
for n in ['step','cycle','sample','order','wing','fit','contact','access','land','axial','offset']:print(n,len(rd(n)))
s=[]
for shoe,land,err,lo,w,key in product([.245,.255],[.010,.020],[.005,.010],[.265,.275],[.915,.925],[.875,.885]):
 s.append(dict(shoe=shoe,land=land,error=err,lo=lo,w=w,t=key,common=min(.265+.915-key,lo+w-key)-max(.275,lo,shoe+land+err)))
wr('sorted',s)
for a in (.005,.01):print(a,min(r['common']for r in s if r['error']==a))
