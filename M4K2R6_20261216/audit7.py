from load7 import *
import itertools
from math import hypot,sqrt
from collections import Counter
def d(r,k):return float(r[k])
D=readcsv('dp/secondary.csv')
assert len(D)==66000
dpmax=0;ct=Counter()
for q in D:
 x=lambda k:d(q,k)
 err=[x('side')*(sqrt(65)+sqrt(14.25))*.5*x('dog')+x('pinT')-x('T'), x('r')*(x('Y2')-x('Y1'))-x('pinT'),x('X1')+x('X2')+x('sh1')+x('sh2')-x('sign')*abs(x('N'))]
 for s,n in [(-1,'1'),(1,'2')]:
  u=x('pull')+s*x('r')*x('phi')
  y=s*x('r')*x('q')+x('u')+x('dy')
  v=y-max(-x('half'),min(x('half'),y))
  fac=x('wallK')*max(0,1-x('clearance')/max(1.e-20,hypot(u,v)))
  err.extend([x('X'+n)-fac*u,x('Y'+n)-fac*v])
 dpmax=max(dpmax,*map(abs,err))
 if max(abs(x('Y1')),abs(x('Y2')))>1e-5:ct[q['label'],q['group'],x('sign')]+=1
assert dpmax<1e-6,dpmax
for q in readcsv('dp/summary.csv'):assert ct[q['label'],q['group'],d(q,'sign')]==int(q['pin'])
print('DP contact and moment',len(D),dpmax)
idx={q['name']:q for q in readcsv('flange/results.csv')}
fs=readcsv('flange/witness.csv')
err=0.
for q in fs:
 x=lambda k:d(q,k)
 u=np.array([x('dx'),x('dz')]);z=idx[q['name']]
 dy=u-np.array([d(z,'ex'),d(z,'ez')])
 Q=d(z,'C')*dy*max(0,1-d(z,'gap')/max(np.linalg.norm(dy),1e-20))
 H=np.radians([90,210,330])
 T=np.stack([np.sin(H),-np.cos(H)],1)
 J=np.c_[np.repeat(T,2,axis=0),np.tile([16.5,18.3],3)]
 g0=np.array(list(itertools.product([-.005,.005],repeat=3))[int(q['corner'])])
 h=J@np.r_[u,x('theta')]-g0.repeat(2)
 v=d(z,'K')/2*(h-np.clip(h,-d(z,'g'),d(z,'g')))
 err=max(err,max(abs(v-[x('f'+str(i))for i in range(1,7)])),max(abs(J.T@v+np.r_[Q,0]-[x('Fx'),x('Fz'),x('My')])))
print('flange',len(fs),err);assert len(fs)==312 and err<1e-6
S=readcsv('coupled.csv')
assert len(S)==33792
# independent integration of the nine-hole resultant for each row
ang=np.radians(np.arange(10,360,40))
X=32*np.stack([np.cos(ang),np.zeros_like(ang),np.sin(ang)],axis=1)
res=0
for i in range(0,len(S),len(F)):
 table=S[i:i+len(F)]
 u=Rvec/np.maximum(R[:,None],1e-12)
 G=F-u*np.array([d(q,'RB') for q in table])[:,None]
 B=M+np.cross(e,4*F-u*np.array([d(q,'momentB') for q in table])[:,None])
 a=G[:,None,:]/9+np.cross(B[:,None,1:2]*e,X)/(9*32**2)
 a[:,:,1]+=2*(B[:,2:3]*X[:,0]-B[:,0:1]*X[:,2])/(9*32**2)
 p=(abs(a[:,:,1])+np.hypot(a[:,:,0],a[:,:,2])/.18).max(1)
 res=max(res,max(abs(p-[d(q,'P9') for q in table])),np.max(abs(np.cross(X,a).sum(1)-B)))
print('interface',len(S),res);assert res<1e-6
for name in ['P7A','P7W']:
 data=readcsv('light/'+name+'densebox.csv')
 assert len(data)==92
 for cat in ['foot','challenge']:
  c=max(readcsv('light/'+name+'dense'+cat+'.csv'),key=lambda r:d(r,'peak'))
  j=int(c['j']);v=next(x for x in data if int(x['j'])==j%2 and x['r']==c['r'])
  ix=ids.index(dict(i=int(c['h']),m=int(c['m']),f=int(c['share']),group=cat))
  phi=j*np.pi/3;U=np.array([[np.cos(phi),0,-np.sin(phi)],[0,1,0],[np.sin(phi),0,np.cos(phi)]])
  f1=group(F,M+np.cross(e,31.6*F),6,53,0)[ix,j]@U
  y=lambda k:d(v,k)
  mo=np.cross([53-y('r'),-32.1-y('y'),-y('z')],f1)
  sig=np.linalg.solve([[y('Iz'),-y('Iyz')],[-y('Iyz'),y('Iy')]],[-mo[2],mo[1]])
  bound=abs(f1[0])/y('A')+abs(sig[0])*max(y('yh')-y('y'),y('y')-y('yl'))+abs(sig[1])*max(y('zh')-y('z'),y('z')-y('zl'))
  print(name,cat,bound);assert abs(bound-d(c,'peak'))<1e-6
