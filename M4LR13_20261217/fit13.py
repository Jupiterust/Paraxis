from math import *
from joint12 import table,write
r=[]
for tol,z,y in [(0,0,0),(.005,.005,0),(.005,.005,.010),(.005,.005,.015),(.01,.01,0),(.005,.005,.05)]:
 A=.015-tol;B=.020-tol
 for deg in [0,.05,.1,.2,.3,.4]:
  t=radians(deg)
  a=t*(A/5.15)/(A/5.15+max(0,B-y)/7.6)
  dim=0
  for gap,j,off,b in [(A,5.15,0,a),(B,7.60,y,t-a)]:
   L=gap-(.8+tol/2)*(1/cos(b)-1);d=off/cos(b)+j*tan(b)
   if L<d:dim=None;break
   dim+=sqrt(L*L-d*d)
  r.append(dict(tol=tol,z=z,y=y,deg=deg,width=A+B,axial=None if dim is None else dim-2*z-.50*deg/360,phaseAdvance=.5*deg/360))
write('fit',r)
r=[]
for row in table('hub/j13'):
 if row['tag']!='RS' or row['key']!='LC':continue
 f=float(row['P0']);P=float(row['cap_P'])
 th=float(row['delta'])*720
 for shift in [0,.001,.002,.005,.010]:
  C=float(row['ca'])+2/(50000*pi*(7**2-6.01**2))
  r.append(dict(P0=f,C=C,elastic=f*C,deg=th,loss=shift,P0left=max(0,f-shift/C),free=max(0,shift-f*C)))
write('fitLoss',r)

