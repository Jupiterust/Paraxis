from profile4 import *
from scipy.integrate import cumulative_trapezoid as integ
import csv
E=69000.
out=[]
def row(test,input,mm,limit=None):out.append(dict(test=test,input=input,mm=mm,for_025=limit))
for dx in [.04,.01]:
 x=np.linspace(-254,254,round(508/dx)+1);d=np.array([depth(t) for t in x]); w=26-2*d
 I=(22*w**3-20.4*23**3)/12
 def bow(k):
  theta=integ(k,x,initial=0)
  z=integ(theta,x,initial=0)
  return abs(z-z[-1]*(x-x[0])/508).max()
 for mode,k in [('imbalance_MPa',22*d*(13-d/2)/E/I),('gradient_K',23e-6/w)]:
  base=bow(k)
  print(dx,mode,base,.025/base,.0272/base)
  if dx==.01:
   for a in [.5,1,5,10,20]:row(mode,a,base*a,.025/base)
 if dx==.01:
  # asymmetric pass, centroid shifts and remaining inertia
  for f in [.1,.25,1]:
   h=d*f
   b=26-2*d+h;A=b*22-20.4*23;z=-b*22*h/(2*A)
   J=(22*b**3-20.4*23**3)/12+22*b*(h/2)**2-A*z*z
   # net unbalanced slice on the side with extra stock
   gain=bow(22*h*(13-d+h/2+z)/E/J)
   print('rough 10MPa',f,gain*10)
   row('rough_leftover_mm_at_10MPa',.7*f,gain*10,.025/gain)
for L in [508,125,60]:
 val=L**3/(48*E*I.min());print('beam',L,10*val);row('beam_mm_at_10N',L,val*10,.025/val)
for L in [20.4,8,4]:
 val=L**3/(48*E*6*.8**3/12);print('wall',L,10*val);row('wall_mm_at_10N',L,val*10,.025/val)
u=np.linspace(0,1,100001)
for L in [1,2,4,6]:
 k=.7*abs(60*u*(1-u)*(1-2*u))/L**2/(1+(.7*30*u*u*(1-u)**2/L)**2)**1.5
 print('profile',L,'Rmin',1/k.max(),'slope',.7*1.875/L,'flat',min(zones[i+1][0]-zones[i][1]for i in range(len(zones)-1))-2*L)
 row('radius_mm',L,1/k.max())
with open('manufacture.csv','w',newline='')as f:
 c=csv.DictWriter(f,fieldnames=out[0]);c.writeheader();c.writerows(out)

