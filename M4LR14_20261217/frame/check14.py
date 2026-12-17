"""Independent two point Gauss integration over each active interval."""
from wing14 import *
rows=list(csv.DictReader(open("balance.csv")))
data=list(csv.DictReader(open("sample.csv")))
audit=[]
for r in rows:
 def f(k):return float(r[k])
 err=max(abs(f('T')-f(j)) for j in ['A_force','B_force'])
 for j in 'xy':
  err=max(err,abs(f('K')*f('a'+j)-f('T')*(f('A_c'+j)-f('B_c'+j))))
 d=dict(case=len(audit)+1,err=err,rawA='',rawB='')
 for face in ['A','B']:
  if f('withdrawal') or f('k')!=2e5 or f('K')!=1e4 or f('q_mrad')!=5:continue
  y,h,u,v,cut=np.array([[float(t[j]) for j in ['y','dy','u','v','relief']] for t in data if t['style']==r['style'] and t['band']==r['band'] and t['face']==face]).T
  X=(v+u)/2+np.array([[-1.],[1.]])*(v-u)/np.sqrt(12)
  z=f('ax')*(X-2.25)+f('ay')*y
  P=f('k')*np.maximum(0,f('z'+face)-cut+(.001*f('q_mrad')*y-z if face=='A' else z))
  F=P*(v-u)*h/2
  d['raw'+face]=max(abs(F.sum()-T),abs((F*X).sum()-f(face+'_cx')*T),abs((F*y).sum()-f(face+'_cy')*T))
 audit.append(d)
write('check',audit)
for k in ['err','rawA','rawB']:
 val=max(float(t[k])for t in audit if t[k]!='')
 print(k,val);assert val<1.e-7
