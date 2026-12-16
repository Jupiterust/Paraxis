"""A1. Simultaneous contact via local complementary energy, no use of other teams' solvers."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np,csv,json,math
from pathlib import Path
import support
from support import extra
support.profiles=json.loads(Path("final_profile.json").read_bytes())
from scipy.linalg import cho_factor,cho_solve
p=Path(__file__).parent
def rows(k):return list(csv.DictReader((p/k).open(encoding='utf-8-sig')))
def write(k,a):
 with (p/k).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
L=418.5042041589329;a=200.5495503844436
E=69000.;I=np.pi*(14**4-11**4)/64;GJ=2*E*I/2.66
def bearing(side,step,change,k,dd):
 diam=dd if side=="D" else 6
 ends=[(-9,-6.5),(-6,-.05),(.05,6),(6.5,9.25)]
 if side=='C':ends[0]=(-8.5,-6.5);ends[-1]=(6.5,8.75)
 z=[];w=[]
 for l,r in ends:
  n=round((r-l)/step)
  z.extend(l+(.5+np.arange(n))*(r-l)/n);w.extend([(r-l)/n]*n)
 t=np.array(z);w=np.array(w);inside=abs(t)<6.5
 # Integrate shear and bending by 2 Gauss points, starting from the left face.
 h=np.diff(t)/2
 x=np.hstack([t[:-1]+h*(1+q/np.sqrt(3)) for q in [-1,1]])
 arm=x[:,None]-t
 V=(arm>0).astype(float)
 U=V*arm
 D=np.tile(h,2)
 H=((U.T*D)@U/(np.pi*diam**4/64)+(V.T*D)@V*2.6/(.9*np.pi*diam**2/4))/205000
 W=H+np.diag(1/(w*k))
 A=np.kron(np.stack([inside,t*inside,~inside,t*(~inside)],axis=0),np.eye(2))
 g=np.where(inside,.02,.01)
 if change:g=np.where(inside,.010+np.interp(abs(t),[4.5,5.25,6],[0,.00125,.005]),.006)
 return t,w,inside,np.kron(W,np.eye(2)),A,g
def run(row,step,change,fit,k=80000,mode='local',new=1,plug=True,od='integrated',strong=2,span=35,rootK=0,dd=6,ret=81,ends=0,pc=20,pd=20,free=True,strip=.5,width=14,kbed=80000,armflex=True):
 r={k:float(v) for k,v in row.items() if k not in ('case','side','scenario')}
 T,B,Z,O=np.eye(4)
 n=Z/L;h=r['h'];d=np.array([r['de'],r['dt']]);b=np.array([-d[1],d[0]])
 P=np.outer(d,T)+np.outer(b,B);D=P-np.outer(b,Z-L*h*O)
 C=np.array([-1000*r['Me_Nm']*O,a*n-1000*r['Mt_Nm']*O])-P
 N=np.array([-n-r['Qn']*O,n,n-2*h*O])
 Q=N.T@N/10000+np.outer(T,T)*(L-2*(55+span))/GJ
 # Preserve the archive sign of cross(CD,CO); close nominal triangle on each normalized input.
 cd=np.array([a,0])-L*d
 lc=381.29542519976195;ld=150.
 j=np.array([-cd[1],cd[0]])
 t=(cd@cd+lc*lc-ld*ld)/(2*(cd@cd))
 Oxy=t*cd+np.sqrt(lc*lc/(cd@cd)-t*t)*j
 ray=Oxy/lc;dr=(Oxy-cd)/ld
 assert abs(dr@dr-1)<1e-10
 tangent=np.array([-ray[1],ray[0]])
 sr,=[i for i in stiff if i['mode']=='local' and int(i['new'])==new]
 ca,cb,hb,hn=[float(sr[k]) for k in ['Caa','Cbb','CbN','CNN']]
 coeff=np.array([[ca,0,0],[0,cb,hb],[0,hb,hn]])
 mat=np.array([ray@C,tangent@C,N[0]])
 # Cylinder coordinates u from C or D towards O. 12-point Gauss quadrature.
 def flexibility(seg):
  A=np.zeros((3,3))
  for l,h,da,db,ia,ib,Emod in seg:
   for t,w in zip(*quad):
    u=l+(h-l)*(1+t)/2
    do=da+(db-da)*(t+1)/2;di=ia+(ib-ia)*(t+1)/2
    ii=np.pi*(do**4-di**4)/64;ar=np.pi*(do**2-di**2)/4
    A+=w*.5*(h-l)/Emod*np.array([[1.33/ii,0,0],[0,1/ii,u/ii],[0,u/ii,u*u/ii+2.66/(.85*ar)]])
  return A
 def journal(length,end):
  A=np.pi*(14**2-8**2)/4;I=np.pi*(14**4-8**4)/64
  b=np.array([0.,1.,length-93])
  return flexibility([(length-end,length-93,14,14,8,8,205000)])+np.outer(b,b)*(24/(3*205000*I)+2.66/(.85*205000*A*24))
 dia,hole=map(float,mode.split('/'))
 # retain old C terminal, connect over s=105..301.295, root represented by equivalent cylinder
 coeff+=flexibility([(80,lc-105,dia,dia,hole,hole,E),(lc-105,lc-98,dia,dia,14,14,205000)])
 Q+=mat.T@coeff@mat
 def m(x):return B-(L-x)*n+2*h*max(0,L/2-x)*O
 bend=np.zeros(4)
 dt=np.array([-dr[1],dr[0]])
 md=np.array([dr@D,dt@D,N[2]])
 U=flexibility([(10,12,12,12,0,0,205000),(12,16,12,14,0,0,205000),(16,21,14,14,0,0,205000),(21,52,14,14,8,8,205000)])
 Q+=md.T@U@md
 Rc=C+lc*np.outer(tangent,N[0]);Rd=D+ld*np.outer(dt,N[2])
 assert np.max(abs((Rc+Rd)[:,:3]))<1e-12
 if rootK:
  for X in [mat,md]:
   xx=X[1]+((lc if X is mat else ld)-ret)*X[2]
   Q+=np.outer(xx,xx)/rootK
 CU=U.copy();end=55+span
 for l,u in [(end,L/2),(L/2,L-end)]:
  for sign in [-1,1]:
   x=(l+u)/2+sign*(u-l)/2/np.sqrt(3)
   Q+=np.outer(m(x),m(x))*(u-l)/(2*E*I)
   bend+=m(x)*min(x,L-x)*(u-l)/(4*E*I)
 # additional short-end flex sensitivity, no claim that the interfaces are bonded
 if ends:
  for l,rr,iv in [(10,50,np.pi*14**4/64),(50,end,I+np.pi*10.76**4/64 if ends==1 else I)]:
   for x0,x1 in [(l,rr),(L-rr,L-l)]:
    ml=m(x0);mr=m(x1);mm=(ml+mr)/2;dm=mr-ml
    Q+=((np.outer(mm,mm)+np.outer(dm,dm)/12)+np.outer(T,T)*1.33)*(rr-l)/(E*iv)
 # closed rigid, compliant zero-gap, or fully open band and tongue spring comparison
 gaps=[(.1,N[0]),(.1,N[1]),(.1,N[2])]
 if fit:
  for x in [50+(span+5)/2,L-50-(span+5)/2]:
   Q+=np.outer(m(x),m(x))/(1e5*span**2/2)+np.outer(T,T)/(2*253006.10365*5.91858748**2)
   for v,y in [(m(x),.04/span),(T,.01/5.91858748)]:
    if fit==2:gaps.append((y,v))
 if plug:
  # surrogate free seat only: double flat angular takeup plus radial tilting. No feedback from hole friction or shoulder.
  gaps.extend([(.008543,C[0]),(.04/21,C[1]+24*N[0])])
 systems=[]
 for j,K,F in zip('CPD',[C,P,D],[[r['Ce'],r['Ct']],d*r['Pax']+b*r['Ptrans'],d*r['Dax']-b*r['Ptrans']]):
  t,w,inside,W,A,g=bearing(j,step,j in change,k,dd)
  rhs=np.vstack([np.outer(F,O),K[1],-K[0]])
  systems.append((t,w,inside,W,A,g,np.vstack([rhs,-rhs])))
 systems+=extra(row,mat,md,O,lc,ld,d,b,dt,tangent,r,strip,width,kbed,armflex)
 # eliminate constraints A f = rhs*[x;1]. Start feasible at x=0.
 u=np.zeros(4);u[3]=1
 A0=np.vstack((mat[0],md[0]))
 if free:
  assert abs(np.linalg.det(A0[:,:2]))>1e-3
  u[:2]=np.linalg.solve(A0[:,:2],-A0[:,3])
  basis=np.r_[np.linalg.solve(A0[:,:2],-A0[:,2]),1].reshape(3,1)
  basis/=np.linalg.norm(basis)
 else:basis=np.eye(3)
 fs=[A.T@np.linalg.solve(A@A.T,R@u) for t,w,inside,W,A,g,R in systems]
 def cost(x,fs,eps):
  val=x@Q@x/2
  for y,v in gaps:val+=y*np.hypot(v@x,eps*np.linalg.norm(v[:3]))
  for f,(_,_,_,W,A,g,R) in zip(fs,systems):
   val+=f@W@f/2+g@np.sqrt(eps**2+np.sum(f.reshape(-1,2)**2,axis=1))
  return val
 for eps in (30,3,.3,.03,.003,.0003,.00003):
  for it in range(90):
   H=Q[:3,:3].copy();grad=(Q@u)[:3];blocks=[]
   for y,v in gaps:
    e=eps*np.linalg.norm(v[:3]);norm=np.hypot(v@u,e)
    grad+=y*(v@u)*v[:3]/norm
    H+=y*(e/norm)**2/norm*np.outer(v[:3],v[:3])
   for f,(_,_,_,W,A,g,R) in zip(fs,systems):
    vals=f.reshape(-1,2);rad=np.sqrt(eps**2+np.sum(vals**2,axis=1))
    unit=vals/rad[:,None]
    q=W@f+(g[:,None]*unit).ravel()
    block=W.copy()
    for h0 in range(2):
     for h1 in range(2):block[h0::2,h1::2].flat[::len(g)+1]+=g/rad*((h0==h1)-unit[:,h0]*unit[:,h1])
    Y=cho_solve(cho_factor(block),np.column_stack([q,A.T]))
    Y0=Y[:,0];U=Y[:,1:]
    Z1=np.linalg.solve(A@U,np.column_stack([A@Y0,R[:,:3]]))
    V=U@Z1;V[:,0]-=Y0
    grad+=R[:,:3].T@Z1[:,0]
    H+=R[:,:3].T@Z1[:,1:]
    blocks.append((q,V,Z1))
   step3=basis@np.linalg.solve(basis.T@H@basis,-basis.T@grad);du=np.r_[step3,0.]
   dfs=[V[:,0]+V[:,1:]@step3 for q,V,_ in blocks]
   norm=max(max(np.max(abs(df)) for df in dfs),np.linalg.norm(du))
   if norm<1e-5 and (eps>0.00004 or max(max(abs(q-s[4].T@z1[:,0])) for (q,v,z1),s in zip(blocks,systems))<1e-8 and max(abs(basis.T@grad))<1e-8):break
   base=cost(u,fs,eps)
   alpha=1.
   for _ in range(40):
    cand=[f+alpha*df for f,df in zip(fs,dfs)]
    if norm<1e-5 or cost(u+du*alpha,cand,eps)<=base+1e-12:break
    alpha/=2
   u+=alpha*du;fs=cand
  else:raise ValueError((it,norm,step,eps,change,fit,u))
 data=dict(index=r['index'],case=row['case'],side=row['side'],step=step,fit=fit,change=change,k=k,mode=mode,new=new,plug=plug,Pn=n@u,T=u[0]/1000,Bp=u[1]/1000,Bd=b@D@u/1000,twist_deg=math.degrees(u[0]*(L-2*(55+span))/GJ),bow_mm=abs(bend@u),stationary=max(abs(basis.T@grad)))
 aa,bb,cn=mat@u
 rot=coeff@mat@u
 v=md@u
 if free:assert max(abs(A0@u))<1e-7
 data.update(free=free,pc=pc,pd=pd,ret=ret,ends=ends,od=od,strong=strong,span=span,rootK=rootK,diam=dd,Dr=dr[0],Ds=dr[1],Cr=ray[0],Cs=ray[1],Dn=v[2],D_Ta=v[0],D_Bb=v[1],Dtheta=1000*np.linalg.norm((CU@v)[:2]),Dv=(CU@v)[2],MpinD=m(65 if span==25 else 72)@u/1000,MpinP=m(L-(65 if span==25 else 72))@u/1000,rootC=np.linalg.norm(Rc@u)/1000,rootD=np.linalg.norm(Rd@u)/1000)
 data.update(C_Ta=aa,C_Bb=bb,Cn=cn,th_mrad=1000*np.linalg.norm(rot[:2]),v_mm=rot[2],Kce=C[0]@u,Kct=C[1]@u)
 for j,K,f,(q,V,Z1),(t,w,inside,W,A,g,R) in zip('CPD',[C,P,D],fs,blocks,systems):
  assert max(abs(A@f-R@u))<2e-5
  assert max(abs(q-A.T@Z1[:,0]))<1e-6
  z=f.reshape(-1,2)
  pr=np.linalg.norm(z,axis=1)/w/(dd if j=="D" else 6)
  M=np.maximum(0,t[:,None]-t)@z
  data[j]=np.linalg.norm(K@u)/1000
  data[j+'_liner']=max(pr[inside]);data[j+'_ear']=max(pr[~inside]);data[j+'_pin']=max(np.linalg.norm(M,axis=1))*32/np.pi/(dd if j=="D" else 6)**3
  data[j+'_tilt_mrad']=1000*np.linalg.norm(Z1[2:4,0]-Z1[6:8,0])
  data[j+'_gap_error']=max(abs(q-A.T@Z1[:,0]))
 for j,f,(q,V,Z1),(t,w,inside,W,A,g,R) in zip('CD',fs[3:],blocks[3:],systems[3:]):
  y=f.reshape(-1,2)
  data.update(strip=strip,width=width,kbed=kbed,armflex=armflex)
  data[j+'res']=max(abs(A@f-R@u));data[j+'dual']=max(abs(q-A.T@Z1[:,0]))
  assert data[j+'res']<1e-6 and data[j+'dual']<1e-7
  M=np.maximum(0,t[:,None]-t)@y
  data[j+'shaft']=max(np.linalg.norm(M,axis=1))*32*14/(np.pi*(14**4-8**4))
  for i,m0 in [(2,inside),(3,~inside)]:
   prefix=j+str(i)
   V=y[m0].sum(0);M=(t[m0]-np.mean(t[m0]))@y[m0]
   data[prefix+'R']=np.linalg.norm(V);data[prefix+'M']=np.linalg.norm(M)/1000
   data[prefix+'p']=max(np.linalg.norm(y[m0],axis=1)/w[m0])/14
  strips.append(dict(j=j,s=t.tolist(),R=y.tolist()))
 return data

e=Path('E:/Paraxis')
poses=rows(e/'M4J_20261216/host/poses.csv')
stiff=rows(e/'M4J2R2_20261216/upstream/stiffness.csv')
quad=np.polynomial.legendre.leggauss(12)
src=[r for r in rows(e/'M4J2_20261216/balance/share.csv') if r['scenario']=='ref']
strips=[]
def work(tag,indices):
 import sys
 results=[]
 for idx,fit,spacing,width,kbed,arms in indices:
  y=run(src[idx],.125,'CPD',fit,mode='22/19',pc=14,pd=14,strip=spacing,width=width,kbed=kbed,armflex=arms)
  results.append(y)
  print(tag,len(results),idx,*[round(y[k],3) for k in ['T','C2p','C3p','D2p','D3p','C2M','C3M','Cshaft']],flush=True)
 write(tag+'.csv',results)
 (p/(tag+'.json')).write_text(json.dumps(strips,separators=(',',':')))
 strips.clear()
if __name__=='__main__':
 work('critical',[(i,1,dx,w,kb,af) for i in [46,82,83] for dx,w,kb,af in [(.25,14,80000,True),(.5,6,80000,True),(.5,14,20000,True),(.5,14,200000,True),(.125,14,80000,True)]])
 work('final',[(i,f,.5,14,80000,True) for i in range(88) for f in (1,2)])
