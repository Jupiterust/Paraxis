from build18 import *
from audit17 import read,write
from itertools import product
from math import *
# static and charted clock error
s=[]
x,y=ears(4.285)[1]
for half,shift,err,deg in product([x,x+.85],[0,.25],[0,.1],[0,1,2,3,5,10,19,45,90,135,180]):
 ang=radians(deg)
 X=abs(half*cos(ang))+abs((y+shift)*sin(ang))
 Ym=(y+shift)*cos(ang)-abs(half*sin(ang))
 Yp=(y+shift)*cos(ang)+abs(half*sin(ang))
 dist=sqrt(half*half+(y+shift)**2)
 s.append(dict(x=half,y=y+shift,error=err,deg=deg,xmax=X+.45+err,ymin=Ym-.45-err,ymax=Yp+.45+err,bound=min(3.8-X-.45-err,Ym-.45-err-4.65,7.5-Yp-.45-err),stem=dist-.45-err-4.5,hole=.15-err))
write('clock',s)
a=[]
for L,B,H,P,stiff in product([55,100,160,200],[10],[7],[1,5,10,25],[1,.4]):
 I=B*H**3/12*stiff
 a.append(dict(axis='arm',L=L,B=B,H=H,P=P,fraction=stiff,I=I,stress=P*L*H/2/I,bend=P*L**3/(3*210000*I),deg=degrees(P*L**2/(2*210000*I))))
for L,P in product([7.6],[1,2,5,10]):
 I=pi*.9**4/64
 a.append(dict(axis='tip',L=L,B=.9,H=.9,P=P,fraction=1,I=I,stress=P*L*.45/I,bend=P*L**3/(3*210000*I),deg=degrees(P*L**2/(2*210000*I))))
write('flex',a)
w=[]
for k in keys:
 T=axis(*k);b=dims(k)[0]
 for d in [0,3,6]:
  p=T@np.array([0,0,b-4.635-d,1])
  w.append(dict(k=k,t=4.635+d,x=p[0],y=p[1],z=p[2],feedX=-T[0,1],feedY=-T[1,1],feedZ=-T[2,1],axX=T[0,2],axY=T[1,2],axZ=T[2,2]))
write('frame',w)
print(x,y)
for r in s:
 if r['x']>2 and not r['y']>5.7 and r['error']==.1: print(r['deg'],round(r['bound'],3))

