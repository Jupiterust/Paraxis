from calc import *
u=list(csv.DictReader(open('secondary.csv')))
lines=[]
for label in ('ref','edge','hard','shift','offset'):
 for sig in (1,-1):
  for group in ('foot','challenge'):
   rows1=[r for r in u if r['label']==label and float(r['sign'])==sig and r['group']==group]
   def v(k):return np.array([float(t[k])for t in rows1])
   def pairmax(a,b):return np.maximum(abs(v(a)),abs(v(b)))
   def orig1(name):return np.array([float(orig[key(r)][name])for r in rows1])
   f=v('dog');ax=v('X1')+v('X2')+v('sh1')+v('sh2')
   p=v('r')*(v('Y2')-v('Y1'))
   eq=[v('near')+v('far')+f+v('innerA')+v('innerB')-orig1('V'), 2.5*v('near')+37.5*v('far')-2.7*f+5.5*v('innerA')+34.5*v('innerB')+6.6*(v('sh2')-v('sh1'))+v('r')*(v('X2')-v('X1'))-orig1('M'),ax-sig*abs(v('N')),p+v('side')*R*f-v('T'),v('q')-v('theta')-U*(v('T')-p)+C*p,v('ky')*v('u')+v('Y1')+v('Y2')]
   qc=np.max(np.abs(eq));assert qc<1.e-5
   for j in (1,2):
    x=v('pull')+(-1)**j*v('r')*v('phi')
    y=(-1)**j*v('r')*v('q')+v('u')+v('dy')
    y=y-np.clip(y,-v('half'),v('half'))
    rho=np.hypot(x,y);d=v('wallK')*np.maximum(0,rho-v('clearance'))
    assert max(abs(np.hypot(v('X'+str(j)),v('Y'+str(j)))-d))<1.e-6
   pin=pairmax('Y1','Y2')>1.e-5
   o=dict(group=group,label=label,sign=sig,count=len(rows1),priorSlot=int(sum(v('slotRoom')<0)),pin=int(sum(pin)),inner=int(sum(pairmax('innerA','innerB')>1.e-5)),near=round(max(abs(v('near'))),2),pinNm=round(max(abs(p))/1000,4),wall=round(max(np.maximum(np.hypot(v('X1'),v('Y1')),np.hypot(v('X2'),v('Y2')))),2),dog=round(max(abs(f)),2),nonplanar=round(max(abs(v('Y1')+v('Y2'))),4),err=qc)
   lines.append(o);print(*o.values())
with open('summary.csv','w',newline='')as file:
 w=csv.DictWriter(file,list(lines[0]));w.writeheader();w.writerows(lines)
