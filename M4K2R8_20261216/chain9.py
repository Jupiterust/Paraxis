from core9 import *
from scipy.optimize import root
from pilots8 import flex,x,EI,ro,ri,t,ang,solve
cfg=readcsv('shoulder/full.csv')
codes=sorted(set(int(max([r for r in cfg if r['tag']==tag and r['group']==grp and int(r['sign'])==sign],key=lambda a:float(a['P']))['idx']) for tag in ['single','opposite','nom'] for grp in ['foot','challenge','Q1','450'] for sign in [1,-1]) | {1312,1313,1232,707,741,749})
at=x<27.6;b=.05*sum((28.5-x[at])/EI[at]);c=.05*sum(1/EI[at]);kn=69000/(.05*sum(1/(np.pi*(ro**2-ri**2))[at]))
rho=1.7396;kc=5e5/(4*rho);kb=30000;km=1/(1/kc+1/kn);joint=km+kb;kr=5e5/(1+5e5*c);beta=b*kr
ks=1/(flex-beta*b+1/20000)
phi=np.radians(np.arange(10,360,40))
pos=np.array([np.cos(phi),0*phi,np.sin(phi)]).T*32
G=np.vstack([np.tile(np.eye(3),9),np.hstack([np.cross(v,np.eye(3)).T/32 for v in pos])])
def modes(a):return np.c_[np.cos(2*a),np.sin(2*a),np.cos(3*a)]
B9=modes(phi);B6=modes(ang)
A6=np.c_[np.ones(6),np.cos(ang),np.sin(ang)]
bins=(np.sqrt(3.44**2+(16-3.44**2)*(np.arange(4)+.5)/4)[:,None,None]*np.c_[np.cos(np.arange(64)*np.pi/32),np.sin(np.arange(64)*np.pi/32)]).reshape(-1,2)
D=np.zeros((27,3));D[1::3]=B9
def calc(i,direction,err,gap,k9,kw,dead,P,dx=.025):
 f=direction*F[i];m=direction*M[i];u=direction*Rvec[i]/R[i];h=m+np.cross(e,f*32.5)
 H=np.array([h[2],-h[0]])
 T=f[[0,2]]
 # front connections, virtual work at radius 32. point x=-1 is reference.
 target=np.r_[f,(m+4*np.cross(e,f))/32]
 x0=np.arange(round(5.6/dx))*dx-2.8+.5*dx
 xb=x0>-1
 T9=np.c_[np.tile(u,(len(x0),1)),(x0[:,None]+1)*np.cross(e,u)/32]*xb[:,None]
 z=np.c_[np.ones(len(x0)),x0]
 K9=k9*np.ones(27)
 if dead>=0:K9[3*dead:3*dead+3]=0
 # rigid mode solution of rear bearing(s)
 off=t*(direction*err*.001*np.array([1,-1,-1,-1,-1,-1]))[:,None]
 p,q=solve(ks,.04,off,np.ones(6))
 alpha=(H+beta*T)/(3*53**2*joint+6*kr)
 start=np.r_[np.linalg.solve((G*K9)@G.T,target),R[i]/308000,0.,np.zeros(3),direction*p[i,:2]+beta*alpha,direction*p[i,2],f[1]/(6*joint),53*alpha]
 off*=direction
 def eq(y,detail=False):
  d=y[:6];bear=y[6:8];w=y[8:11];s=y[11:14];v=y[14:17];a=v[1:]/53
  strip=55000*dx*np.maximum(0,z@bear+T9@d-.001*gap*xb)
  q9=K9*(G.T@d-D@w)
  delta=s[:2]+t*s[2]-off-beta*a
  rad=np.linalg.norm(delta,axis=1)
  shear=ks*np.maximum(0,1-.04/np.maximum(1e-15,rad))[:,None]*delta
  mm=kr*a-beta*shear
  n=joint*(A6@v+B6@w)
  # retain only non-rigid circumferential axial harmonics
  res=np.r_[G@q9+T9.T@strip-target,z.T@strip+[-R[i],1e6*bear[1]],-D.T@q9+B6.T@n+kw*(B6.T@B6)@w,shear.sum(0)-T,(shear*t).sum()-m[1]/53,A6.T@n+np.r_[0,mm.sum(0)/53]-np.r_[f[1],H/53]]
  if not detail:return res
  j=q9.reshape(9,3);a9=abs(j[:,1])+np.linalg.norm(j[:,[0,2]],axis=1)/.18
  need=np.linalg.norm(mm,axis=1)/rho-km*n/joint
  out=dict(idx=i,**ids[i],sign=direction,err=err,gap=gap,k9=k9,kw=kw,dead=dead,dx=dx,R=R[i],RB=strip[xb].sum(),Barm=strip@(x0+1)*0+strip[xb]@(x0[xb]+1),shoulder=abs(bear[1])*1e6*4*27.3/(27.3**2+26.5**2),nine=max(a9),ninej=a9.argmax(),warp=max(abs(B6@w)),peak=max(np.linalg.norm(shear,axis=1)),P=max(need),bolt=max(-kb*n/joint),edge=(P-max(need))/(np.pi*(16-3.44**2)),res=max(abs(res)))
  return out,dict(d=d.tolist(),bearing=bear.tolist(),w=w.tolist(),rear=y[11:].tolist(),q9=j.tolist(),N=n.tolist(),Q=shear.tolist(),m=mm.tolist(),u=u.tolist(),f=f.tolist(),M=m.tolist())
 sol=root(eq,start,tol=1e-10)
 if max(abs(eq(sol.x)))>1e-6:raise ValueError((i,direction,err,gap,k9,kw,dead,max(abs(eq(sol.x)))))
 return eq(sol.x,True)
if __name__=='__main__':
 print(codes,flush=True)
 rows=[];raw=[]
 for direction,err in [(1,20),(-1,-20),(-1,20),(1,-20)]:
  for i in codes:
   for gap,k9,kw,dead in [(40,1e10,1e10,-1),(40,5e4,4e4,-1),(40,5e4,1e4,-1),(40,5e4,2e5,-1),(10,5e4,4e4,-1),(40,2e5,4e4,-1),(40,1e4,4e4,-1)]+[(40,5e4,4e4,j) for j in range(9)]:
    out,r=calc(i,direction,err,gap,k9,kw,dead,1100)
    rows.append(out);raw.append(r)
 out9('chain.csv',rows);Path('forces.json').write_text(json.dumps(raw,separators=(',',':')))
 for grp in ['foot','challenge']:
  for gap,k9,kw,dead in sorted(set((r['gap'],r['k9'],r['kw'],r['dead']>=0)for r in rows)):
   ss=[r for r in rows if r['group']==grp and (r['gap'],r['k9'],r['kw'],r['dead']>=0)==(gap,k9,kw,dead)]
   print(grp,gap,k9,kw,dead,*[round(max(r[k] for r in ss),5) for k in ['RB','shoulder','nine','warp','P','bolt','peak']])
 print('res',max(r['res']for r in rows))
