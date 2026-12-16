from src import *
import math
def get(n):return parse(Path(n+'.csv').read_text(encoding='utf-8-sig'))
from functools import lru_cache
@lru_cache(None)
def C(c,b,width):
 # unit-load fields, explicit integration of their polynomials on each interval
 from numpy.polynomial import Polynomial as P
 ends=sorted(set([-c,c]+[s*b+z*width/2 for s,z in product([-1,1],repeat=2)]))
 out=[]
 for a1 in [(1,1),(1,-1)]:
  f,h=a1;r1=-(f+h)/2-(f-h)*c/(2*b);r2=-(f+h)-r1
  U=0
  for l,r in zip(ends,ends[1:]):
   m=P([c,1])*f
   for y,u in [(-b,r1),(b,r2)]:
    if l>=y+width/2:m+=P([-y,1])*u
    elif width and r>y-width/2:m+=P([-y+width/2,1])**2*(u/(2*width))
   W=(m**2/(2e5*pi*81/64)+m.deriv()**2/(.9*2e5/2.6*pi*2.25)).integ()
   U+=W(r)-W(l)
  out.append(U)
 return sum(out)/4,(out[0]-out[1])/4
def numeric(r):return {k:float(v) for k,v in r.items() if k not in ['name','group','metric','end','kind']}
worst=0
def eq(a,b=0):
 global worst
 worst=max(worst,abs(a-b))
 assert abs(a-b)<1e-6,(r,a,b)
def slip(v,h):return math.copysign(max(abs(v)-h,0),v)
u={(a['name'],a['group']):numeric(a)for a in get('key10')}
for r in get('keyWitness10'):
 p=numeric(r);g=u[r['name'],r['group']];fx=fz=T=0
 e=list(product([-1,1],repeat=3))[int(p['corner'])]
 for i,h in enumerate((90,210,330)):
  tx=math.sin(math.radians(h));tz=-math.cos(math.radians(h))
  V=M=0;n=int(g['n']);m=int(g['p'])
  for j,k in product(range(n),range(m)):
   x=3.48*((j+.5)/n-.5);y=2.4*((k+.5)/m-.5)
   d=p['dx']*tx+p['dz']*tz+p['theta']*(17.62+x)-p['r'+str(i+1)]*x-p['a'+str(i+1)]*y-.001*g['dev']*e[i]
   f=slip(d,.017+0)*80000*3.48/3.6/(m*n)
   V+=f;M+=f*(17.62+x)
  eq(V,p['F'+str(i+1)]);eq(M,p['M'+str(i+1)])
  fx+=V*tx;fz+=V*tz;T+=M
 eq(fx,p['Fx']);eq(fz,p['Fz']);eq(T,p['T'])
print('key',len(get('keyWitness10')),worst);worst=0
for r in get('pinWitness10'):
 p=numeric(r);R=(sqrt(65)+sqrt(14.25))/2;F=p['dog']+p['dog2']
 eq(F+p['near']+p['far']+p['innerA']+p['innerB'],p['V'])
 eq(-2.7*F+2.5*p['near']+37.5*p['far']+5.5*p['innerA']+34.5*p['innerB']+6.6*(p['sh2']-p['sh1'])+p['r']*(p['X2']-p['X1']),p['M'])
 eq((p['dog']-p['dog2'])*p['side']*R+p['pinT'],p['T'])
 eq(p['r']*(p['Y2']-p['Y1']),p['pinT'])
 eq(p['Y1']+p['Y2'],-p['ky']*p['u'])
 eq(p['sh1']+p['sh2']+p['X1']+p['X2'],p['sign']*abs(p['N']))
 for i,j,v in [('1','2',-1),('2','1',1)]:
  x=p['pull']+v*p['phi']*p['r']-p['w'+i]
  y=slip(p['u']+v*p['q']*p['r']+p['dy']-p['t'+i],p['l'])
  K=p['kw']*max(0,1-p['h']/max(math.hypot(x,y),1e-15))
  eq(p['X'+i],K*x);eq(p['Y'+i],K*y)
  b=p['b'];a=p['r']-b
  if b:
   for d,w in [('X','w'),('Y','t')]:
    f=p[d+i];h=p[d+j]
    A,B=C(p['r'],b,p['width'])
    eq(p[w+i],A*f+B*h)
print('pin',len(get('pinWitness10')),worst)
print(sum(int(q['solves']) for q in get('key10')),sum(int(q['n']) for q in get('pin10')))

