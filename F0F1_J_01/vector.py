"""J full vector function. Jet-free interval evaluation at a rational path parameter.
Returns Arb enclosures for the ideal path, not an instruction to choose midpoints."""
from pathlib import Path
import sys,json
from fractions import Fraction as Q
base=Path(__file__).resolve().parent
root=base.parent
sys.path[:0]=[str(base),str(root/'F0F1_S_01'),str(root/'F0F1_resume05/lib')]
from flint import arb as A,ctx
ctx.prec=192
import forces,mass,contact
def exact(x):
 x=Q(x);return A(int(x.numerator))/int(x.denominator)
def read(p):return json.loads(p.read_bytes())
def fibre(i):return read(base/'endpoint_data'/('F%d.json'%i))
def archived(k):
 f,t=forces.load(k)
 return [exact(x) for triple in f for x in triple]+[exact(t) if t is not None else A('.000001')]
def field(q):
 assert 0<=q<=1
 if q in (0,1):
  a=b=int(q)
  row=fibre(a)
 else:
  lo,hi,n,_=next(h for h in read(root/'F0F1_G2_01/result/cover.json')['leaves'] if Q(h[0])<=q<=Q(h[1]))
  row=read(root/'F0F1_G2_01/result'/n)
  # Dyadic enclosure including q. Row endpoints are dyadics.
  den=1<<48
  a=(q*den).__floor__()/den;b=(q*den).__ceil__()/den
  assert lo<=a<=q<=b<=hi
 L,R=[mass.side(row,i,a,b) for i in [0,1]]
 x,y,_=mass.total(L,R)/15
 u=(x+A('.12'))/A('.015');v=(y+A('.125'))/A('.035')
 X=[A(0)]*4320+[A('.000001')]
 for i,j in contact.SIGNS:
  f=A('147.15')*(1+i*u+j*v)/144
  for k in contact.cells(i,j):X[3*k+2]=f
 return X
def path(backend,time):
 assert backend in ('C','D')
 t=Q(time)
 assert 0<=t<=4
 if t==0:return archived('F0')
 if 1<=t<=2:return field(t-1)
 if t==3:return archived(backend+'-Z')
 if t==4:return archived(backend+'-P')
 if t<1:a,b,u=archived('F0'),field(0),t
 elif t<3:a,b,u=field(1),archived(backend+'-Z'),t-2
 else:a,b,u=archived(backend+'-Z'),archived(backend+'-P'),t-3
 return [exact(1-u)*x+exact(u)*y for x,y in zip(a,b,strict=True)]
if __name__=='__main__':
 assert __debug__ and len(sys.argv)==3
 x=path(sys.argv[1],sys.argv[2])
 print(json.dumps([contact.pair(z) if z!=0 else [0,0] for z in x],allow_nan=False))
