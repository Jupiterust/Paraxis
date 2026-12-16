from verify10 import *
worst=0
for r in get('keyWitness10'):
 p=numeric(r);g=u[r['name'],r['group']]
 if r['metric']!='corner':continue
 e=list(product([-1,1],repeat=3))[int(p['corner'])]
 press=[]
 for i,h in enumerate((90,210,330)):
  tx=math.sin(math.radians(h));tz=-math.cos(math.radians(h))
  for x,y in product([-1.74,1.74],[-1.2,1.2]):
   d=p['dx']*tx+p['dz']*tz+p['theta']*(17.62+x)-p['r'+str(i+1)]*x-p['a'+str(i+1)]*y-.001*g['dev']*e[i]
   press.append(abs(slip(d,.017))*80000/3.6/2.4)
 eq(max(press),p['value'])
print('corner',worst)
from numpy.polynomial import Polynomial as Poly
worst=0
results=[]
for r in get('pinWitness10'):
 p=numeric(r);c=p['r'];b=p['b'];w=p['width']
 f,h=[np.array([p['X'+i],p['Y'+i]])for i in '12']
 A=-(f+h)/2-(f-h)*c/(2*b);B=-(f+h)-A
 if r['kind']=='press':
  eq(max(np.linalg.norm(A),np.linalg.norm(B))/(3*(w or 5.156)),p['value'])
 if r['kind']!='bend':continue
 ends=sorted(set([-c,c]+[s*b+z*w/2 for s,z in product([-1,1],repeat=2)]))
 peak=0
 for l1,l2 in zip(ends,ends[1:]):
  Q=Poly([0.])
  for j in (0,1):
   m=Poly([c,1])*f[j]
   for y,t in [(-b,A[j]),(b,B[j])]:
    if l1>=y+w/2:m+=Poly([-y,1])*t
    elif w and l2>y-w/2:m+=Poly([-y+w/2,1])**2*(t/(2*w))
   Q+=m*m
  grid=[l1,l2]+[float(v.real)for v in Q.deriv().roots() if abs(v.imag)<1e-8 and l1<v.real<l2]
  peak=max(peak,max(Q(x)for x in grid))
 exact=math.sqrt(peak)*32/(27*pi)
 diff=exact-p['value'];upper=max(np.linalg.norm(A),np.linalg.norm(B))*w/(8*32**2)*32/(27*pi)
 assert -1e-6<diff<upper+1e-6,(diff,upper)
 results.append(dict(**{k:r[k]for k in ['name','dual','sign','b','width','group','i','ID','end','value']},exact=exact,diff=diff,delta=upper))
save('bendCheck10',results)
print('core pressure',worst,'bend delta',max(z['diff']for z in results))

