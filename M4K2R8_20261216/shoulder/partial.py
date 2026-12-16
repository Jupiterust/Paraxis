from full import *
from scipy.optimize import root
# generalized coords U, 53theta, opening compression, 53tilt, then six local [v,10slope,w]
eye=np.eye(36);V=eye[6:].reshape(6,5,36)
B1=np.linalg.inv([[flex,10*b],[10*b,100*c]])
B2=np.kron(B1,np.eye(2))
beam=np.zeros((5,5));beam[:4,:4]=B2;beam[4,4]=kn
Z=eye[3]+loc/53@eye[4:6]
Y=Z-V[:,4]
J=eye[4:6]/53-V[:,2:4]/10
G=eye[:2]+t[:,:,None]*eye[2]-V[:,:2]
def run(case,P,n):
 v,U,y,alpha,Q,N,m,offset,gap=case
 i=v['idx'];sign=v['sign']
 ext=np.r_[sign*np.r_[T[i],M[i,1]/53,F[i,1],H[i]/53],np.zeros(30)]
 rr=np.sqrt(3.44**2+(16-3.44**2)*(np.arange(n)+.5)/n)
 a=np.arange(n*16)*np.pi/(8*n)
 pts=(rr[:,None,None]*np.c_[np.cos(a),np.sin(a)]).reshape(-1,2)
 B=(Y[:,None,:]+pts@J).reshape(-1,36)
 beamM=V.reshape(-1,36).T@np.kron(np.eye(6),beam)@V.reshape(-1,36)
 d=np.column_stack([flex*Q+b*m,10*(b*Q+c*m),N*km/joint/kn])
 x0=np.r_[U,y,sign*F[i,1]/(6*joint),53*alpha,d.ravel()]
 def eq(u,jac=False,result=False):
  pressure=P/area+kc/area*(B@u)
  bolt=P-kb*(Z@u)
  z=G@u-offset
  r=norm(z);q=20000*np.maximum(1-gap/r,0)
  if result:
   pmin=P/area+kc/area*(Y@u-4*norm(J@u))
   pmax=P/area+kc/area*(Y@u+4*norm(J@u))
   cols=[]
   for j in range(6):
    Lp=pressure.reshape(6,-1)[j]
    R=beam@(V[j]@u)
    vals=np.r_[u[:6],V[j]@u,R[:2],R[2:4]*10,P+R[4],bolt[j],P+R[4]-bolt[j],pmin[j],pmax[j],(Lp>0).mean(),z[j],offset[j]]
    cols.append(dict(**dict(tag=v['tag'],group=v['group'],sign=sign,idx=i,P0=P,n=n,j=j),**dict(zip('Ux Uz t53 center a53 b53 vx vz s10 t10 w Fx Fz m1 m2 normal bolt net edgeMinTrial edgeMax contact zx zz ox oz'.split(),vals,strict=True))))
   return cols
  if jac:
   D=q[:,None,None]*np.eye(2)+np.maximum(0,np.sign(r-gap))[:,None,None]*20000*gap/r[:,None,None]**3*z[:,:,None]*z[:,None,:]
   return beamM+Z.T@(kb*(bolt>0)[:,None]*Z)+B.T@((pressure>0)[:,None]*B)*(kc/len(pts))+G.reshape(-1,36).T@(D@G).reshape(-1,36)
  return beamM@u+P*V[:,4].sum(0)-ext-Z.T@bolt.clip(min=0)+B.T@pressure.clip(min=0)*(area/len(pts))+G.reshape(-1,36).T@(q[:,None]*z).ravel()
 sol=root(eq,x0,jac=lambda u:eq(u,True),tol=1e-11)
 err=max(abs(eq(sol.x)))
 assert err<1e-6,(v,P,err)
 cols=eq(sol.x,result=True)
 for row in cols:row['residual']=err
 assert min(r['bolt'] for r in cols)>0
 return cols
allrows=[];summary=[]
for case in cases:
 v=case[0]
 if v['group'] not in ['foot','challenge']:continue
 for n in [3,6]:
  for P in (350,600,900,1100,1250):
   rows1=run(case,P,n)
   allrows+=rows1
   q=min(rows1,key=lambda r:r['edgeMinTrial'])
   summary.append(dict(tag=v['tag'],group=v['group'],idx=v['idx'],sign=v['sign'],P=P,n=n,j=q['j'],edge=q['edgeMinTrial'],contact=q['contact'],edgeMax=max(r['edgeMax']for r in rows1),bolt=max(r['bolt']for r in rows1),S=max(np.hypot(r['Fx'],r['Fz'])for r in rows1),res=q['residual']))
   if v['tag']=='opposite' and v['sign']==-1 and n==6:print(summary[-1])
save('partial',allrows);save('summary',summary)
print(max(r['residual'] for r in allrows))

