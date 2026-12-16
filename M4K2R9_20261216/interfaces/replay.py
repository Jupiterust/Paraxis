from base10 import read
from pathlib import Path
s=read('verify9.py').replace('Witness9','Witness10').replace('key9','key10').replace('pin9','pin10').replace("g['skew']","p['r'+str(i+1)]").replace("g['ax']","p['a'+str(i+1)]").replace("g['profile']*x",'0').replace("+p['Qx']","").replace("+p['Qz']","")
s=s.replace("def numeric",'''from functools import lru_cache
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
def numeric''')
s=s[:s.index('    dm=')]+'''    A,B=C(p['r'],b,p['width'])
    eq(p[w+i],A*f+B*h)
'''+s[s.index("print('pin'"):]
s=s.replace("q['N']","q['solves']")
Path('verify10.py').write_text(s,encoding='utf8')

