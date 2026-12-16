from pilots8 import *
import csv,hashlib
p=Path('E:/Paraxis/M4K2R7_20261216')
for row in (p/'SHA256.txt').read_text().splitlines():
 h,n=row.split('  ',1)
 if n in ['seat_witness.csv','seat_stiffness.csv','pilots8.py']:assert hashlib.sha256((p/n).read_bytes()).hexdigest().upper()==h
def save(fn,d):
 with open(fn+'.csv','w',newline='') as fp:
  w=csv.DictWriter(fp,fieldnames=list(d[0]));w.writeheader();w.writerows(d)
at=x<27.6;b=.05*sum((L-x[at])/EI[at]);c=.05*sum(1/EI[at]);loc=53*np.c_[np.cos(ang),np.sin(ang)]
h=M+32.5*np.cross(e,F)
H=np.c_[h[:,2],-h[:,0]]
T=F[:,[0,2]]
kn=1/(.05*sum(1/(math.pi*(ro**2-ri**2))[at])/69000)
area=math.pi*(16-3.44**2);rho=(16+3.44**2)/16
k=5e5;kc=k/(4*rho);kb=30000;km=1/(1/kc+1/kn);joint=km+kb;rate=kb*km/joint
print(kn,kc,km,joint,rate)
kr=k/(1+k*c);beta=kr*b;ks=1/(flex-beta*b+1/20000)
norm=lambda x:np.linalg.norm(x,axis=-1)
rows=[];cases=[]
for tag,gap,dev in [('nom',.04,0),('single',.04,.02),('tight',.02,.01),('opposite',.04,-.02),('tightrev',.02,-.01)]:
 for sign in (1,-1):
  off=sign*t*(dev*np.array([1,-1,-1,-1,-1,-1]))[:,None]
  u,Q=solve(ks,gap,off,np.ones(6));Q*=sign
  alpha=sign*(H+beta*T)/(3*53**2*joint+6*kr)
  U=sign*u[:,:2]+beta*alpha
  N=joint*alpha@loc.T+sign*F[:,1:2]/6
  m=kr*alpha[:,None,:]-beta*Q
  need=norm(m)/rho-N*km/joint
  high=norm(m)/rho+N*km/joint
  j=need.argmax(1)
  for ii,r in enumerate(ids):
   q=j[ii]
   rows.append(dict(tag=tag,sign=sign,idx=ii,**r,j=q,P=need[ii,q],N=N[ii,q],mom=norm(m[ii,q]),S=norm(Q[ii,q]),high=max(high[ii]),tie=max(N[ii]*kb/joint)))
  for g in ['foot','Q1','450','challenge']:
   sel=[r for r in rows[-1408:] if r['group']==g]
   v=max(sel,key=lambda r:r['P']);i=v['idx']
   print(tag,sign,g,i,*(round(v[z],3)for z in ['P','N','mom','S']),round(max(r['high'] for r in sel),2))
   cases.append((v,U[i],sign*u[i,2],alpha[i],Q[i],N[i],m[i],sign*off,gap))
save('full',rows)


