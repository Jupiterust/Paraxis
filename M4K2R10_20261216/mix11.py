from prep11 import *
import exact11 as h
data=readcsv(k9/'chain.csv')
ids=[j for j,r in enumerate(data)if (float(r['k9']),float(r['kw']),int(r['gap']))==(50000,40000,40)]
assert len(ids)==600
lo,hi=sorted(float(v['kb']) for v in readcsv(k/'stiff.csv') if v['name']=='long' and v['k']=='300000.0' and v['P']=='1200')
lo=min(float(v['kb']) for v in readcsv(k/'stiff.csv')if v['name']=='long')
K=hi
u=lambda kb:.001/(1/kb+1/h.km)
p=(1200+21.55*u(K))/.95
cases=[];raw=[]
def go(tag,j,e,mask,kb,P):
 d,w=h.case(j,data[j],P,e,kb)
 d.update(tag=tag,mask=mask,id=len(cases));cases.append(d);raw.append(w)
def show(tag):
 s=[a for a in cases if a['tag']==tag]
 print(tag,len(s),sum(x['edge']<0 for x in s),min(s,key=lambda x:x['edge']),max(s,key=lambda x:x['bolt']),max(s,key=lambda x:x['pmax']),flush=True)
for j in ids:
 for e in [0,1,-1]:
  go('ref',j,e,-1,K,np.ones(6)*1200)
show('ref')
out10('broad.csv',cases)
top=set([392,398,401,408,414])
for key in ['edge','bolt','pmax']:
 top.update(v['row'] for v in sorted(cases,key=lambda d:d[key],reverse=key!='edge')[:5])
print('top',top,p,flush=True)
for j in sorted(top):
 for e in [0,1,-1]:
  for m in range(64):
   high=np.array([(m>>l)&1 for l in range(6)])
   kb=lo+(K-lo)*high
   for tag,P in [('cold',(.95+.1*high)*p-u(kb)*(21.55-10*high)),('hot',(.95+.1*high)*p+u(kb)*(1.55+10*high))]:
    go(tag,j,e,m,kb,P)
for tag in ['cold','hot']:show(tag)
out10('mix.csv',cases);Path('mix.json').write_text(json.dumps(raw,separators=(',',':')))
print('max residual',max(v['res']for v in cases),flush=True)
