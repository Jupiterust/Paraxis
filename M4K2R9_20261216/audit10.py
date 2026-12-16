from core10 import *
from math import pi,cos,sin,sqrt
def close(a,b,t=1e-6):
 assert abs(a-b)<t,(a,b)
A=lambda d,r=0:pi*(d*d-r*r)/4
for s in ['K09.step','K09_arms.step','K09_parts.csv']:
 assert h6(Path(s))==h6(k9/s)
f=[]
for d in [2.5,3,4]:
 c=sum(64*(b**3-a**3)/(3*pi*550000*w**4)for a,b,w in [(0,3.2,d),(3.2,6.2,d-.1 if d==2.5 else d-.2),(6.2,30,d+.6)])
 f.append(c);print('tool',d,c/f[0],.05/c)
plate=get('servicePlate.step')[0]
for j in range(6):
 p=[53*cos(j*pi/3),0,53*sin(j*pi/3)]
 gg=bolt(1.6,p,-65,-39.5)
 close(g.dist(plate,gg),.2)
 disk=bolt(4,p,-42.1,-40.1)
 close(common6(plate,disk),2*pi*(16-1.8**2))
for fn,n in [('serviceB.step',22),('K10A.step',176)]:
 parts=get(fn);assert len(parts)==n and all(valid(x)[:2]==(1,True) for x in parts)
 print(fn,n,'valid')
dct={};E=210000
for r in readcsv('thread/teeth.csv'):
 t=float(r['k']);a=A(4.6 if r['name']=='base' else 5,3)
 # independent shooting on first tooth force using superposition
 def run(q):
  seq=[q]
  for j in range(int(r['n'])-1):
   s=sum(seq);seq.append(seq[-1]+.5*t/E*(s/a-(1-s)/A(2.38)))
  return np.array(seq)
 f=run(0);b=run(1)-f;w=f+b*((1-f.sum())/b.sum())
 assert max(abs(w-np.fromstring(r['w'],sep=' ')))<1e-8
 if r['mode']=='hot' and r['trial']=='harsh':
  delta=.5*(1-w.cumsum()[:-1]).sum()/(E*A(2.38))+w[-1]/t
  dct[r['name'],t]=(delta,a,w[0])
for r in readcsv('stiff.csv'):
 d,a,q=dct[r['name'],float(r['k'])]
 close(d,float(r['thread_flex']),1e-12)
 kb=1/(d+(float(r['l1'])/A(float(r['dia']))+float(r['l2'])/a)/E)
 close(kb,float(r['kb']),.0001)
 rate=float(r['rate']);close(.95*float(r['target'])-21.55*rate,1200)
 if float(r['peak'])>2230:
  F=float(r['peak']);print('hot',kb,F,q,F/A(2.38),F*q/(pi*2.38*.25))
print('tooth and stiffness OK')
s=json.loads(Path('sections.json').read_bytes());errs=[]
for r in json.loads(Path('branch_raw.json').read_bytes()):
 cut=next(c for c in s[str(r['i'])]['cuts'] if c['x']==r['x'])
 D=sum(np.array(v['mat']) for v in cut['section'])@r['coeff']
 x=r['x'];a,b,c=r['F'];u,v,w=r['M']
 errs.append(max(abs(D-[a,x*b-w,v+x*c])))
 for j,seg in enumerate(cut['section'][:2]):
  close(np.dot(seg['mat'][0],r['coeff']),r['b'+str(j+1)])
assert max(errs)<1e-6
print('section',len(errs),max(errs))
for k in ['key','pin']:
 errs=[]
 for row in readcsv('interfaces/'+k+'Witness10.csv'):
  p={a:float(b) for a,b in row.items() if a not in ('group','name','end','kind','metric')}
  if k=='key':
   errs.extend([p['F1']-(p['F2']+p['F3'])/2-p['Fx'],sqrt(.75)*(p['F2']-p['F3'])-p['Fz'],sum(p['M'+str(j)]for j in [1,2,3])-p['T']])
  else:
   errs.extend([(p['dog']-p['dog2'])*p['side']*(sqrt(65)+sqrt(14.25))/2+p['r']*(p['Y2']-p['Y1'])-p['T'],p['sign']*abs(p['N'])-p['X1']-p['X2']-p['sh1']-p['sh2']])
 print(k,len(errs),max(map(abs,errs)))
 assert max(map(abs,errs))<2e-6
print('A1 independent arithmetic checks OK')

