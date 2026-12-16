from common7 import *
labels=readcsv(P/'final.csv');oldR=readcsv(k6/'interfaces.csv')
W=[];ids=[];e=np.array([0.,1.,0.])
for h,j,l,f,F0,M0 in loads():
 m=mnum(j,l);side=labels[h]['side'];t=scenes['II_L_080' if h<96 else labels[h]['case']]
 U=ms(t,side,m,phase[m])[:3,:3].T@ms(t,side,m,phase[m],spin=True)[:3,:3]
 W.append(np.r_[U@F0,U@M0]);ids.append(dict(i=h,m=m,f=f,group=flag(h)))
F=np.array(W)[:,:3];M=np.array(W)[:,3:]
V=F.copy();V[:,1]=0
Rvec=(21*V-np.cross(e,M))/18;R=np.linalg.norm(Rvec,axis=1)
assert max(abs(R-[float(q['R'])for q in oldR]))<1e-6
def group(F,M,n,r,az):
 t=np.radians(az+np.arange(n)*360/n);X=r*np.array([np.cos(t),0*t,np.sin(t)]).T
 G=np.vstack([np.tile(np.eye(3),n),np.hstack([np.cross(x,np.eye(3)).T for x in X])])
 B=np.c_[F,M];Q=B@np.linalg.pinv(G).T;assert np.max(abs(Q@G.T-B))<1e-6
 return Q.reshape(-1,n,3)
def split(gap,kt,ratio=1,k=1000,dx=.05):
 # constrained circumferential shoulder rotational spring and unilateral radial strips
 x=np.arange(round(5.6/dx))*dx-2.8+dx/2
 b=x>-1;gaps=gap*b;W=55*dx*k*np.where(b,ratio,1)
 active=np.ones((len(R),len(x)),bool)
 for it in range(50):
  H=active*W;u=H.sum(1);v=H@x;w=H@(x*x)+kt
  c=R+H@gaps;d=H@(gaps*x);det=u*w-v*v
  assert min(det)>0
  y=(w*c-v*d)/det;theta=(u*d-v*c)/det
  z=y[:,None]+theta[:,None]*x-gaps
  if np.all(active==(z>0)):break
  active=z>0
 else:raise ValueError('strip convergence')
 normal=W*np.maximum(z,0)
 assert np.max(abs(normal.sum(1)-R))<1.e-6 and np.max(abs(normal@x+kt*theta))<1e-6
 RB=normal@b;arm=normal@((x+1)*b)
 unit=Rvec/np.maximum(R[:,None],1e-14)
 G=F-RB[:,None]*unit;H=M+np.cross(e,4*F-arm[:,None]*unit)
 Q=group(G,H,9,32,10)
 S=np.linalg.norm(Q[:,:,[0,2]],axis=2);p=(abs(Q[:,:,1])+S/.18).max(1)
 N=kt*abs(theta)*4*27.3/(27.3**2+26.5**2)
 return np.array([RB,arm,theta*1000,N,p,S.max(1),normal.max(1)/(55*dx)]).T
if __name__=='__main__':
 rows=[];grid=[];fields=['RB','momentB','mrad','shoulder_N','P9','S9','pressure']
 for gap,kt,ratio in [(g,K,1) for g in (0,5,10,40)for K in (0,1e5,1e6,1e7,1e8)]+[(g,1e6,r)for g in (5,40)for r in (.25,2)]:
  q=split(gap*.001,kt,ratio,dx=.025);a=split(gap*.001,kt,ratio,dx=.05)
  grid.append(dict(gap=gap,K=kt,rho=ratio,**dict(zip(fields,np.max(abs(q-a),axis=0)))))
  if not gap: assert max(abs(q[:,4]-[float(r['fullP']) for r in oldR]))<1e-6
  for j,v in enumerate(q):rows.append(dict(**ids[j],gap=gap,K=kt,rho=ratio,R=R[j],**dict(zip(fields,v))))
  if ratio==1 and gap in [0,5,10,40] and kt in [0,1e6,1e8]:
   print(gap,kt,*[np.round(q[[p['group']==cat for p in ids]].max(0),3) for cat in ['foot','challenge']])
 save7('coupled.csv',rows);save7('grid.csv',grid)
 print('grid',*[max(r[k]for r in grid)for k in fields])
