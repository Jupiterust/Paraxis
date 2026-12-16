import numpy as np
from math import pi
def mat(r,b,width,x):
 a=np.array([-(b+r),r-b])/(2*b)
 v=np.array([1.,0.])
 M=(x[:,None]+r)*v
 S=np.tile(v,(len(x),1))
 for t,c in [(-b,a),(b,a[::-1])]:
  if not width:
   q=(x>t)*1.;m=np.maximum(x-t,0.)
  else:
   h=x-t+width*.5;w=np.clip(h,0,width);q=w/width;m=q*(h-w*.5)
  M+=m[:,None]*c;S+=q[:,None]*c
 return M,S
def integral(r,b,width):
 assert width<=2*min(5.16-b,b)+1e-8
 p,q=np.polynomial.legendre.leggauss(4)
 a=sorted(set([-r,r]+[b*i+width*j*.5 for i in [1,-1] for j in [1,-1]]))
 out=np.zeros((2,2))
 for x,y in zip(a,a[1:]):
  M,S=mat(r,b,width,(p+1)*(y-x)*.5+x)
  out+=(y-x)*.5*(M.T@(M*q[:,None])/(2e5*pi*81/64)+S.T@(S*q[:,None])/(.9*2e5/2.6*pi*2.25))
 return out
def grid(r,b,width,n=32):
 x=np.unique([x for i in [1,-1] for x in np.linspace(i*b-width*.5,i*b+width*.5,n+1)])
 return mat(r,b,width,x)[0]

