from build18 import *
from audit17 import read,write,N
from math import pi
def station(h,f):
 d,l,r,end,B=spec(h);R=(d-.43)/2; rmax=1.01*d/2
 for k in keys:
  T=axis(*k);a,_=dims(k)
  sh,w,c,cap=[g.tx(f[k+'_'+q],np.linalg.inv(T))for q in ('monobloc','washer','clip','cap')]
  def test(u,v,case,z):
   results.append(dict(tag=h,k=k,case=case,z=z,volume=common6(u,v),dist=g.dist(u,v)))
  def tr(u,z):
   A=np.eye(4);A[2,3]=-z
   return g.tx(u,A)
  # full annular sweep for expanded clip; outer radius is a proxy
  for name,v in [('shaft',sh),('plate',w)]:
   test(g.ring(8.55,rmax,a-end-8,end+8-r+.97+.035),v,'entry'+name,.97)
   test(g.ring(8.55,R+.001,a-r+.015,.97),v,'close'+name,.97)
  for z in [0,.04,.12]:
   test(tr(w,z),c,'endplay',z)
  for z in [0,.09,.35,.82,1.4,2.9,4.5]:
   test(tr(w,z),sh,'plateIn',z)
  for z in [0,30,60,90,150]:
   m=np.eye(4);u=radians(z);m[:2,:2]=[[cos(u),-sin(u)],[sin(u),cos(u)]]
   test(g.tx(c,m),sh,'clipRotate',z)
  if k=='LC':
   for z in [R,rmax]:
    tmp=ring(d,a-r,z)
    for x,y in ears(z):
     pin=g.cyl(.45 if d==9 else .65,a-r-7.15,8,x,y)
     test(pin,tmp,'pinInHole',z)
     test(pin,sh,'pinAtShaft',z)
     test(pin,w,'pinAtPlate',z)
   test(g.ring(8.55,R,a-end-3,end+3-r+1),sh,'unspread',R)
  print(h,k,flush=True)
if __name__=='__main__':
 import sys
 results=[]
 for h in sys.argv[1]:
  f={k:q for k,(q,x) in loadset('J18'+h+'_fitted').items()}
  station(h,f);write('service'+h,results);results=[]

