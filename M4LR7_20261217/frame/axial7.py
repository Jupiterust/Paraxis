from math import *
import csv
r=[]
for state,rmin,rmax,groove,S,t,R,tt in [('nominal',1.9975,1.9975,1.95,2.29,.68,2.25,.25),('tol',1.995,2,1.945,2.2925,.675,2.245,.24)]:
 # key may wander to the opposing edge, so near edge can reach groove and far edge up to 2 rmax-groove
 d=2*rmax-groove
 L=S+(S-R)-groove
 chord=2*sqrt(R**2-d**2)
 A=R**2*acos(d/R)-d*sqrt(R**2-d**2)
 # Ear bore maximum free edge, shoe may be unsupported there
 gap=max(0,2*(2.27 if state=='nominal' else 2.275)-2*R)
 print(state,L,d,A,chord,gap)
 for mode,b in [('pair',2.4),('one',1.2),('half_contact',.60)]:
  assert chord >= b/(2 if mode=='pair'else 1)
  # Compare old full-segment mean with centered strip of actual trial width.
  wings=2 if mode=='pair'else 1
  p=1/(A*wings)
  h=b/2/wings
  As=h*sqrt(R**2-h**2)+R**2*asin(h/R)-2*d*h
  assert 0<As<A
  clip=1/(wings*As)
  vm=hypot(6*L/(b*t*t),sqrt(3)*1.5/(b*t))
  r.append(dict(state=state,mode=mode,arm=L,t=t,width=b,p_N=p,strip_mm2=As*wings,strip_p_N=clip,vm_N=vm,VM72=vm*72.018,VM88=vm*88.45,VM114=vm*113.77))
  print(mode,'p,vm,72,88,114',p,vm,72.018*vm,88.45*vm,113.77*vm)
 print('ear bending per N',6*.85/(6*tt**2),'ear tip height,blank length',1.44,.47+pi*.845/2)
with open('axial.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
