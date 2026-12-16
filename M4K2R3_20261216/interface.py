from common4 import *
# Clamped face ideal rigid annulus, uniform elasticity and tangential stick.
R=22.;r=10.3;rb=16;rh=2.15
A=math.pi*(R*R-r*r-6*rh**2);I=math.pi/4*(R**4-r**4-6*rh**4)-3*math.pi*rh**2*rb**2
# opposed, worst case unloading by |Fy|. Pressure >= pmin, shear <= qmax
s=boltgroup();out=[]
for h,j,k,f,F,M in loads():
 v=F.copy();v[1]=0
 a=abs(F[1]);tilt=np.linalg.norm(M[::2]);T=abs(M[1]);Q=np.linalg.norm(v)
 N=F[1]/6+(M[2]*s[:,0]-M[0]*s[:,2])/(3*rb**2)
 B=v/6+M[1]*np.cross([0,1,0],s)/(6*rb**2)
 B[:,1]=N
 assert np.linalg.norm(B.sum(0)-F)<1e-7 and np.linalg.norm(np.cross(s,B).sum(0)-M)<1e-7
 peak=max(abs(N));shear=max(np.linalg.norm(B[:,::2],axis=1))
 seal=(a+A*R*tilt/I)/6
 qs=Q/A+T*R/(2*I)
 # diam. core scenario 3.1 mm, engagement 3.5, projected thread shear estimate
 entry=dict(h=h,j=j,k=k,f=f,load=flag(h),absN=peak,shear=shear,seal=seal,q_bound=qs)
 for mu in [.12,.18,.25]:
  entry['remain_'+str(int(100*mu))]=seal+A*qs/(6*mu)
 # sensitivity: target 1600N each with retained fraction 75%; conservative maxima independent
 entry.update(p_min_1200=6*(1200-seal)/A,bolt_upper=(1600+peak)/(math.pi/4*3.1**2),head_upper=(1600+peak)/(math.pi/4*(7.5**2-4.3**2)),thread_avg=(1600+peak)/(.5*math.pi*3.5*3.5))
 out.append(entry)
write4('interface.csv',out)
print('A,I',A,I)
for case in ['foot','Q1','450','challenge']:
 a0=[r for r in out if r['load']==case]
 print(case,*[round(max(r[z] for r in a0),2) for z in list(out[0])[5:]],'min_pressure',round(min(r['p_min_1200']for r in a0),3))
 print([sum(v['remain_'+str(q)]>1200 for v in a0) for q in [12,18,25]])
a=readcsv(prev/'groups6.csv')[::2]
print('replay absN, shear',max(abs(r['absN']-float(v['peak_abs_y'])) for r,v in zip(out,a)),max(abs(r['shear']-float(v['peak_shear'])) for r,v in zip(out,a)))
