from couple9 import *
import csv,itertools
from pathlib import Path
# Check reaction and displacement on the original contact planes from the printed poses.
out=[]
for table in ('reaction','wide_reaction'):
 rows=rd('frame/'+table)
 for tag in ['QN','QS','QF','QE']:
  a=np.load(tag+'_tray.npz'); X=a['X']; Y0=np.array([0.,-88,0])
  for temp,extra in itertools.product([-60,-40,0,60],([0,.06]if table=='reaction' else [.08])):
   data=[r for r in rows if r['tag']==tag and int(r['delta'])==temp and float(r['opening'])==extra]
   assert len(data)==104 and np.array_equal(a['ix'],[int(r['ix'])for r in data]) and np.array_equal(a['flip'],[float(r['flip'])for r in data])
   vals=lambda fields:np.array([[float(r[key])for key in fields]for r in data])
   x=vals(['x','y','z']);w=vals(['rx100','ry100','rz100'])/100
   F0=np.array([0,0,-6.934317])
   bal=np.tile(np.r_[F0,np.cross([-1.768956,-.144825,131.834322]-Y0,F0)],(104,1))
   pt=np.zeros((104,4));Z=np.zeros_like(pt)
   for k,(ang,side) in enumerate(itertools.product((110,170),(-1,1))):
    n=np.array([np.cos(np.deg2rad(ang)),0,np.sin(np.deg2rad(ang))]);e=np.array([0,1,0]);b=np.cross(n,e)
    for l,m,j in itertools.product([-1,1],repeat=3):
     center=72*n+e*(88*side+6*m)
     idx=np.argmin(np.linalg.norm(X-center,axis=1));assert np.linalg.norm(X[idx]-center)<1e-7
     base=a['D'][idx*6:idx*6+6].T
     d=n*(11*l)+b*(13*j)-e*m;v=center+d-Y0
     rel=x+np.cross(w,v)-base[:,:3]-np.cross(base[:,3:],d)
     for direct,gap in [(n*l,.18),(b*j,.065 if side<0 else .10)]:
      pen=-(rel@direct+gap+23e-6*temp*(v@direct+gap)+(extra if ang==110 else 0))
      force=np.clip(pen,0,None)*1000
      pt[:,k]+=force;Z[:,k]+=force*direct[2]
      bal+=force[:,None]*np.r_[direct,np.cross(v,direct)]
   err=np.max(abs(vals('ABCD')-pt))
   assert err<1e-8 and np.max(abs(bal))<1e-6
   out.append(dict(tag=tag,temp=temp,extra=extra,n=len(data),err=err,balance=abs(bal).max(),C0=sum(pt[:,2]<1e-8),D0=sum(pt[:,3]<1e-8),minZ=Z.min()))
wr('trayAudit',out)
print('tray',sum(x['n']for x in out),max(x['balance']for x in out))
for r in rd('frame/wing'):
 b=float(r['b']);T=float(r['T'])/(2 if r['mode']=='pair'else 1)
 hi=np.sqrt(2.245**2-2.05**2) if r['mode']=='biased' else b/2
 y=np.linspace(hi-b,hi,4097)
 p=T/np.trapezoid(np.sqrt(2.245**2-y*y)-2.05,y)
 M=T*(.4875 if r['style']=='R9' else .385)
 vm=np.sqrt((M/(b*.675**2/6))**2+3*(1.5*T/(b*.675))**2)
 assert abs(p-float(r['p']))<.001 and abs(vm-float(r['vm']))<1e-8
print('wing',len(rd('frame/wing')))
# compare ring load by virtual work against axial stop displacements
r=rd('hub/ring9')
for tag in options:
 d=np.load(tag+'.npz')
 S=[t for t in r if t['tag']==tag]
 a,b,q,W,z,D=[d[k]for k in ('a','b','q','W','z','drag')]
 R=lambda k:np.array([float(t[k]) for t in S]).reshape(104,4).T
 f2,f3=R('F2'),R('F3')
 assert abs(W-f2-f3).max()<1e-8 and abs((q-f3)*z-D*abs(z)).max()<1e-7
 loc=options[tag].get('loc',.05);free=options[tag].get('free',.58)
 g1=np.array([loc,loc,free,free])[:,None];g2=np.array([free,free,loc,loc])[:,None]
 assert abs(f2*(a+np.sign(f2)*g1)).max()<1e-7 and abs(f3*(b+np.sign(f3)*g2)).max()<1e-7
 assert abs(R('ring')-np.maximum(np.maximum(f2,-f3),0)).max()<1e-8
print('ring',len(r),max(float(t['ring'])for t in r))
from scipy.linalg import eigvalsh
d=np.load('arm/fineQC2_2.4.npz');M=d['M'];C=d['C']
checks=[]
for tag in ['PN','PS','QN','QS','QF','QE','edge41']:
 a=np.load(tag+'.npz')
 loads=np.concatenate([a['w'][0],a['w'][4]],axis=1)
 peak=np.zeros(len(C))
 for f in np.array_split(loads.T,13):
  s=M@f.T
  J2=np.sum(s[:,3:]**2,axis=1)+.5*((s[:,:3]-s[:,:3].mean(1,keepdims=True))**2).sum(1)
  peak=np.maximum(peak,np.sqrt(3*J2.max(1)))
 r=next(t for t in rd('arm/stress9') if t['model'].startswith('fine') and t['tag']==tag)
 assert abs(peak.max()-float(r['peak']))<1e-6 and abs(peak[C[:,1]<17].max()-float(r['eye']))<1e-6
 checks.append(dict(tag=tag,peak=peak.max(),eye=peak[C[:,1]<17].max(),x=C[peak.argmax(),0],y=C[peak.argmax(),1]))
wr('fineAudit',checks)
print(checks[3])

