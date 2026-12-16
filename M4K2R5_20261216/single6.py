from core6 import *
from math import pi,sqrt
from itertools import product
W=sqrt(65)-sqrt(14.25)-.30;R=(sqrt(65)+sqrt(14.25))/2;L=4.6;K0=253006.10365360818
G=69000/2.66
def dual(x):
 return float(x)
def audit():
 a=[];rows=readcsv(P/'return_dp.csv');assert len(rows)==10560
 for x in rows:
  M,V,T,N,k,gap,lead,n,f,u,w=[float(x[q])for q in 'M V T N k gap lead near far ta tb'.split()]
  assert max(abs(n+f+u+w-V),abs(2.5*n+37.5*f-2.7*(u+w)-M),abs(R*(u-w)-T))<1.e-6
  # free opposite flank, torque all on side s. No extra rotational restraint.
  for s in [1,-1]:
   F=s*T/R;b=(M-2.5*V+5.2*F)/35;c=V-F-b
   assert max(abs(c+b+F-V),abs(c*2.5+b*37.5-2.7*F-M),abs(s*R*F-T))<1e-6
   if min(abs(c),abs(b),abs(F))<1e-7:continue
   def d(v,q,h):return v/q+math.copysign(h,v)
   d0,d1=d(c,k,gap*.5),d(b,k,gap*.5);phi=(d1-d0)/35
   off=d0-5.2*phi
   theta=(d(F,K0,.01)+lead/2-off)/(s*R)
   other=off-s*R*theta-lead/2
   twist=abs(T)*22/G*(1/(pi*(7**4-5.5**4)/2)+1/(pi*5.38**4/2))
   room=.24-.03-.020-.0085*7/5.375-.003-7*math.tan(abs(theta)+twist)
   a.append(dict(i=x['id'],end=x['end'],group=flag(int(x['id'])),side=s,k=k,gap=gap,lead=lead,T=T,N=N,F=F,near=c,far=b,pressure=max(abs(c),abs(b))/54.8,oldPressure=max(abs(n),abs(f))/54.8,tilt=phi,theta=theta,otherExtra=abs(other)-.01,innerRoom=.10+.5*gap-max(abs(d0+(l-2.5)*phi) for l in [5.5,34.5]),slotRoom=room))
 save6('single.csv',a);print('single',len(a),'omitted',len(rows)*2-len(a))
 return a
def face(n,dr,dx,ap,ax,frac,T):
 u=(np.arange(n)+.5)/n
 E=(np.maximum(abs(u-.5)-(.5-frac),0)/frac)**2
 h=(dr*u+E*ap)[:,None]+(dx*u+E*ax)[None,:]
 r=R+(u[:,None]-.5)*W;A=W*L/n**2
 # k=30k, uniform approach as in K05, gradient imposed by tilt
 active=np.ones_like(h,bool);k=30000.
 for j in range(20):
  ang=(T/(k*A)+(h*r*active).sum())/(r*active).sum()
  keep=h<ang
  if np.array_equal(keep,active):break
  active=keep
 Q=k*np.maximum(ang-h,0)
 assert abs(A*(Q*r).sum()-T)<1e-6
 eff=T/(Q.sum()*A);lever=(Q*(5-L*u[None,:])).sum()/Q.sum()
 return dict(peak=Q.max(),border=max(Q[0].max(),Q[-1].max(),Q[:,0].max(),Q[:,-1].max()),fraction=active.mean(),eff=eff,arm=lever,root=4*lever*T/(eff*154.6739642347583))
a=audit();o=[]
for group in ['foot','challenge','Q1']:
 cat=[v for v in a if v['group']==group];T=max(abs(x['T']) for x in cat);b=[x for x in cat if abs(x['T'])>.95*T]
 print(group,len(b),'high',sum(x['slotRoom']<0 for x in b),sum(x['innerRoom']<0 for x in b),sum(x['otherExtra']>0 for x in b))
 for v in 'F near far pressure oldPressure tilt theta otherExtra innerRoom slotRoom'.split():
  print(v,round(min(x[v] for x in b),6),round(max(x[v]for x in b),6))
 if group=='Q1':continue
 # hypothetical severed tongue, only first elastic increment, before secondary contacts
 for err in [2,5]:
  dx=max(abs(x['tilt']) for x in b)*L+err*.001
  dr=max(abs(abs(x['theta'])-.0022)for x in b)*W+err*.001
  for tag,r,z,frac in [('old',.003,.006,.20),('crown',.006,.010,.25),('long',.003,.009,.30)]:
   for t,v in product([-1,1],repeat=2):
    for n in [90,180]:
     # uniform approach, zero of h cancels
     q=face(n,t*dr,v*dx,r,z,frac,T)
     o.append(dict(group=group,err=err,tag=tag,dr=t*dr,dx=v*dx,n=n,**q))
   vals=[x for x in o if x['group']==group and x['err']==err and x['tag']==tag and x['n']==180]
   print(group,tag,err,round(dr,4),round(dx,4),[round(max(x[w] for x in vals),2) for w in ['peak','border','root']])
save6('single_face.csv',o)

