from common8 import *
import math
L=28.5
x=(np.arange(570)+.5)*.05
ro=np.clip(4.4-(x-4.5)*.4/1.5,4,4.4);ro[x>27.6]=3.4
ri=np.where(x>27.6,1.8,2.9)
EI=69000*math.pi/4*(ro**4-ri**4)
flex=.05*sum((L-x)**2/EI);slope=.05*sum((L-x)/EI)
print('flex',flex,'slope',slope,flush=True)
ang=np.arange(6)*math.pi/3
t=np.c_[np.sin(ang),-np.cos(ang)]
# displacement x,z, 53*phi
A=np.concatenate([np.tile(np.eye(2),(6,1,1)),t[:,:,None]],axis=2)
B=A.reshape(12,3)
W0=np.c_[F[:,0],F[:,2],M[:,1]/53]
qa=group(F,M+np.cross(e,32.5*F),6,53,0)
def solve(ks,gap,off,mask):
 D=W0.copy()
 K=mask*ks
 u=np.linalg.solve(B.T@(K.repeat(2)[:,None]*B),D.T).T
 # homotopy transfer unilaterally with a small temporary linear stiffness in the gap
 def calc(U,alpha,deriv=False):
  v=(U@B.T).reshape(-1,6,2)-off
  l=np.maximum(1e-15,np.linalg.norm(v,axis=2))
  p=np.maximum(l-gap,0);dl=K*(alpha*l+(1-alpha)*p)
  Q=v*(dl/l)[:,:,None]
  y=Q.reshape(-1,12)@B-D
  val=.5*((alpha*l*l+(1-alpha)*p*p)*K).sum(1)-(U*D).sum(1)
  if not deriv:return val
  J=(dl/l)[:,:,None,None]*np.eye(2)+(K*(1-alpha)*(l>gap)*gap/l**3)[:,:,None,None]*(v[:,:,:,None]*v[:,:,None,:])
  H=np.einsum('iaj,n i a b,i b k->njk',A,J,A,optimize=True)
  return y,H,val,Q
 for al in [.1,.005,.0001,1e-7,0]:
  for it in range(60):
   y,H,val,Q=calc(u,al,True);r=np.linalg.norm(y,axis=1)
   if max(r)<1e-6:break
   d=np.linalg.solve(H+np.eye(3)*1e-8,y[:,:,None])[:,:,0]
   rate=np.ones(len(y));rate[r<1e-7]=0
   for a in range(32):
    v=u-rate[:,None]*d
    bad=calc(v,al)>val-.0001*rate*(d*y).sum(1)+1e-10
    if not bad.any():break
    rate[bad]*=.5
   u=v
  else:raise ValueError((al,max(r)))
 return u,Q
def run():
 out=[];controls=[]
 for tag,gap,dev,bearing,mode in [('ideal',0,0,20000,0),('nom',.04,0,20000,0),('alt',.04,.02,20000,1),('single',.04,.02,20000,2),('soft',.04,.02,5000,2),('tight',.02,.01,20000,2),('loose',.06,.02,20000,2)]:
  ks=1/(flex+1/bearing)
  off=t*(dev*np.array([(-1)**j if mode==1 else (1 if j==0 else -1)for j in range(6)]))[:,None]
  u,Q=solve(ks,gap,off,np.ones(6))
  S=np.linalg.norm(Q,axis=2);N=abs(qa[:,:,1]);W3=qa.copy();W3[:,:,0]=Q[:,:,0];W3[:,:,2]=Q[:,:,1]
  loc=53*np.c_[np.cos(ang),ang*0,np.sin(ang)]
  assert np.max(abs(W3.sum(1)-F))<1e-6 and np.max(abs(np.cross(loc,W3).sum(1)-M-np.cross(e,32.5*F)))<.00006
  if tag=='ideal':assert np.max(abs(W3-qa))<1e-6
  def stress(r,y):
   return N/(math.pi*(r*r-2.9**2))+S*(L-y)*4*r/math.pi/(r**4-2.9**4)
  # bending displacement relative to front at Y=-31.98 and potential relative motion to rear plate
  v=(u@B.T).reshape(-1,6,2)
  z=.05*sum((L-x)*np.maximum(27.48-x,0)/EI)
  back=np.linalg.norm(v-Q*z,axis=2)
  for i,r in enumerate(ids):
   j=S[i].argmax()
   out.append(dict(**r,tag=tag,active=int(sum(S[i]>1e-6)),peak=S[i,j],pos=j,root=max(stress(4.4,0)[i]),neck=max(stress(4,6)[i]),press=S[i,j]/6.8/1.8,tip=flex*S[i,j],slope_mrad=slope*S[i,j]*1000,shift=np.linalg.norm(u[i,:2]),deg=math.degrees(u[i,2]/53),rear=max(back[i]),front=z*S[i,j],shoulder=max(N[i]+.9*S[i]/((4**2+3.44**2)/16)),dx=u[i,0],dz=u[i,1]))
  for cat in ('foot','challenge','Q1','450'):
   q=[r for r in out if r['tag']==tag and r['group']==cat]
   if cat in ['foot','challenge']:print(tag,cat,min(r['active'] for r in q),*[round(max(abs(r[k]) for r in q),5)for k in ('peak','root','neck','press','tip','slope_mrad','shift','deg','rear','front','shoulder')],flush=True)
   for col in ['peak','neck','shift','deg','rear']:
    p=max(q,key=lambda r:abs(r[col]));h=ids.index({z:p[z] for z in ids[0]})
    for j in range(6):
     controls.append(dict(**p,select=col,j=j,gap=gap,ks=ks,ox=off[j,0],oz=off[j,1],fx=Q[h,j,0],fz=Q[h,j,1],fy=W3[h,j,1],idx=h))
 save8('pilot.csv',out);save8('contact_witness.csv',controls)
if __name__=='__main__':run()
