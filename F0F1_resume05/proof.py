"""Single-node analytic block and Arb proof. No design imports, geometry calls, finite probes or continuation."""
from yaw_gate import yaw_lift_ok
import math,numpy as np
from flint import arb as A,ctx
from scipy.linalg import lu_factor,lu_solve
from ports import native, save
ctx.prec=192
def ball(x,e=0):
 a=np.asarray(x)
 return np.array([A(float(v),float(e)) for v in a.flat],dtype=object).reshape(a.shape)
def mid(a):return np.asarray(a,dtype=float)
def up(x):return math.nextafter(float(A(x).upper()),math.inf)
def lo(x):return math.nextafter(float(A(x).lower()),-math.inf)
def mag(x):return abs(A(x)).upper()
def maxa(v):return max(mag(x) for x in np.asarray(v).flat)
def inf(M):return max(sum(mag(x) for x in r) for r in M)
def vnorm(v):return (v@v).sqrt()
def skew(v):
 a,b,c=v
 return np.array([[A(0),-c,b],[c,A(0),-a],[-b,a,A(0)]],object)
def cross(a,b):return skew(a)@b
def eye(k):return ball(np.eye(k))
X,Y,Z=eye(3)
I=eye(3)
def rot(a,t):return I+skew(a)*t.sin()+(skew(a)@skew(a))*(1-t.cos())
def chk(pred,msg):
 if not pred:raise ValueError(msg)
def ln(x):return [lo(x),up(x)]
def enclosure(x):return [ln(v) for v in np.asarray(x).flat]
def ray(p,t):return np.array([t.sin()*p.sin(),t.cos(),-t.sin()*p.cos()],object)
def unit(x):return x/vnorm(x)
def dunit(x,dx):
 u=unit(x)
 return (dx-u*(u@dx))/vnorm(x)
def dray(p,t,dp,dt):
 return np.array([t.sin()*p.cos()*dp+t.cos()*p.sin()*dt,-t.sin()*dt,t.sin()*p.sin()*dp-t.cos()*p.cos()*dt],object)
def Hcolumns(u,v,R,rest,d,sg,i):
 # Enclosure at exact roots. U=I there, so differential Log is identity.
 oc,od,ce,dp=map(A,d['lengths']);eta=A(d['row'][4])
 a,b,e,f,r,p=u
 l=R@ray(a,b);h=R@ray(e,f);m=cross(l,h)
 n=unit(m)*sg;C=l*oc;D=h*od;E=v+(Z-rot(X,r)@Z)*A('.014')
 c=E-C;P=C+c*eta;B=P-D;g=n@E
 x=unit(c-n*g);y=-n;Q=np.stack([x,y,cross(x,y)],1)
 Rx=rot(X,r);T=Rx@rot(Y,p)
 U=T.T@Q@rest.T
 cols=[]
 for da,db,de,df,dr,dt,ds in eye(7):
  dl=R@dray(a,b,da,db);dh=R@dray(e,f,de,df)
  dn=dunit(m,cross(dl,h)+cross(l,dh))*sg
  dv=np.array([A('.016'),A(0),A('-.005')])*ds*i
  dE=dv-cross(X,Rx@Z)*(dr*A('.014'))
  dc=dE-dl*oc;dB=dl*oc+dc*eta-dh*od
  dg=dn@E+n@dE
  dx=dunit(c-n*g,dc-dn*g-n*dg)
  dQ=np.stack([dx,-dn,cross(dx,y)-cross(x,dn)],1)
  dT=skew(X)@T*dr+Rx@skew(Y)@rot(Y,p)*dt
  W=dT.T@Q@rest.T+T.T@dQ@rest.T
  cols.append([2*(c@dc)/(ce*ce),2*(B@dB)/(ce*ce),dg/ce,*[(W[j,k]-W[k,j])/2 for j,k in [(2,1),(0,2),(1,0)]]])
 return np.array(cols,object).T,U
def mechanics(z,raw,i):
 d=z['des'];last=raw['steps'][-1];v=last['sel'];r,p,y=last['ankle'][i]
 u=np.r_[v['q'][i].flatten(),r,p]
 R=raw['R'];O=raw['orig'][i];rest=np.array(z['rest'][i])
 q=v['q'][i];xyz=v['xyz'][i];n=v['n'][i]
 sg=int(np.sign(n@np.cross(xyz[0]-O,xyz[1]-O)))
 JH,U=Hcolumns(ball(u),ball(raw['feet'][i]-O),ball(R),ball(rest),d,sg,i)
 J=mid(JH[:,:6]);Hs=mid(JH[:,6])
 rhs=np.c_[np.eye(6),-Hs]
 lu,piv=lu_factor(J,check_finite=True)
 chk(np.isfinite(lu).all() and np.all(np.diag(lu)!=0),'LU unresolved')
 ans=lu_solve((lu,piv),rhs,check_finite=True);Y0=ans[:,:6];du=ans[:,6]
 chk(np.isfinite(ans).all(),'LU nonfinite')
 factor=dict(method='partial pivot LU',factor_calls=1,solve_calls=1,shape=[6,6],rhs=rhs,
   row_scale=[1/d['lengths'][2]**2]*2+[1/d['lengths'][2],1.,1.,1.],
   column_scale=[1.]*6,pivots_zero_based=piv.tolist(),packed=lu)
 leg,omega,details=raw['state']['diff'][i]
 vel=leg@du[:4];om=omega@du[:4]
 T=mid(rot(X,A(r))@rot(Y,A(p)))
 Q=v['Q'][i]
 Rplate=Q@rest.T@T.T
 dT=mid(skew(X))@T*du[4]+T@mid(skew(Y))*du[5]
 dplate=mid(skew(ball(om)))@Rplate-Q@rest.T@T.T@dT@T.T
 off=last['offset'][i]
 dv=vel[3]-dplate@off-Rplate@np.array([0,.014*math.cos(r),.014*math.sin(r)])*du[4]
 target=i*np.array([.016,0,-.005])
 mat=np.vstack([raw['plates'][i]-raw['feet'][i],raw['plates'][i]-raw['feet'][i]+[0,0,.008]])
 G=np.zeros((6,6))
 for j in range(2):
  G[j*2:j*2+2,j*2:j*2+2]=np.c_[np.ones(2),raw['state']['card'][j*2+i]['gain']]
 a=raw['N'][i]['core']
 G[4:,4:]=np.diag(z['seeds']['LR'[i]]['axis_sign'])@a['J']@np.array([[0,1],[1-2*i,0]])
 axis=G@du
 c,dd,P,E=xyz[:4];dc,dD,dP,dE=vel[:4]
 origrows=[(c-O)@dc,(dd-O)@dD,(P-dd)@(dP-dD),(E-c)@(dE-dc),(P-c)@(dP-dc),np.cross(om,n)@(E-O)+n@dE]
 poles=[]
 for j,(ph,th) in enumerate(q):
  tr=np.array([math.cos(ph),math.sin(ph)]);tv=np.array([-tr[1],tr[0]])
  alpha,beta=np.deg2rad([(60,50),(65,45)][j]);dph,dth=du[2*j:2*j+2]
  o=np.r_[np.cos(th),np.sin(th)*tr];do=np.r_[-np.sin(th)*dth,np.cos(th)*tr*dth+np.sin(th)*tv*dph]
  for idx,s in enumerate([-1,1]):
   x=(-np.cos(alpha)-s*np.cos(beta)*np.cos(th))/(np.sin(beta)*np.sin(th))
   a0=np.r_[s*np.cos(beta),np.sin(beta)*(x*tr-np.sqrt(1-x*x)*tv)]
   poles.append([a0@o+np.cos(alpha),np.cross([1,0,0],a0)@o*axis[2*j+idx]+a0@do])
 arm=a['A_m_rad']@np.array([du[5],(1-2*i)*du[4]])-a['B_m_rad']*axis[4:]*z['seeds']['LR'[i]]['axis_sign']
 return dict(factor=factor,u=u,sg=sg,U=mid(U),J=J,Hs=Hs,Y=Y0,du=du,axis=axis,G=G,forward=dict(xyz_v=vel,origin_v=dv,angular_matrix=dplate,plate=Rplate,materials_v=dv+mat@dplate.T,material_error=dv-target+mat@dplate.T,rod=arm,original=origrows,poles=poles,proportion=dP-dc-d['row'][4]*(dE-dc)))
@native('assemble')
def assemble(z,raw):
 __import__('ports').enter(locals())
 rows=[mechanics(z,raw,i) for i in range(2)]
 G=np.zeros((12,12))
 for i in range(2):G[6*i:6*i+6,6*i:6*i+6]=rows[i]['G']
 G=G[[0,1,2,3,6,7,8,9,4,5,10,11]]
 return dict(legs=rows,G=G,conjugate=G.T,rates=G@np.r_[rows[0]['du'],rows[1]['du']],method='T2 body-side Log at exact root; T3 physical output order')
def zeros(x,label):
 for val in np.asarray(x,dtype=object).flat:
  chk(val.is_finite() and val.lower()<=0 and val.upper()>=0,label)
def analytic_rest(z,i):
 # Ideal REST from the stored C,E and directed leg normal. Do not modify
 # the stored rotation. Constrain the ideal y by its exact normal geometry.
 src=z['rest_source'];a=ball(src['points_mm'][i])/1000
 x=unit(a[3]-a[0]);b=-ball(src['normal'][i])
 chk(vnorm(b)>A('.99') and abs(b@x)<A('2e-12'),'REST raw axes')
 y=unit(b-x*(x@b))
 source=np.stack([x,y,cross(x,y)],1)
 ref=ball(z['rest'][i]);delta=maxa(source-ref)
 chk(delta<A('2e-12') and maxa(source.T@source-I)<A('1e-12'),'REST source')
 return source,up(delta)
def tangent_back(d,R,rr,ub,sg,vel,side,rep,w):
 # Recover dP from the original CP, DP, plane equations, then dE and dQ
 # from a rigid CPE. No prescribed endpoint velocity enters this recovery.
 ph,th,ph2,th2,r,p=ub;da,db,dc,dd,dr,dp=vel
 oc,od,ce,lDP=map(A,d['lengths']);eta=A(d['row'][4])
 C=R@ray(ph,th)*oc;D=R@ray(ph2,th2)*od
 dC=R@dray(ph,th,da,db)*oc;dD=R@dray(ph2,th2,dc,dd)*od
 m=cross(C,D);n=unit(m)*sg;dn=dunit(m,cross(dC,D)+cross(C,dD))*sg
 T=rot(X,r)@rot(Y,p)
 # The position is taken from the enclosure of the same exact root.
 E=w['foot']-w['origin']+(Z-rot(X,r)@Z)*A('.014')
 P=C+(E-C)*eta;c=P-C;dP0=P-D
 det=c@cross(dP0,n)
 chk(abs(det)>A('1e-10') and det*int(d['side'][2])>A('1e-10'),'CP/DP tangent determinant')
 dP=(cross(dP0,n)*(c@dC)+cross(n,c)*(dP0@dD)-cross(c,dP0)*(dn@P))/det
 dE=dC+(dP-dC)/eta;x=(E-C)/ce;dx=(dE-dC)/ce
 Q=np.stack([x,-n,-cross(x,n)],1)
 dQ=np.stack([dx,-dn,-cross(dx,n)-cross(x,dn)],1)
 dT=skew(X)@T*dr+T@skew(Y)*dp
 Rp=Q@rr.T@T.T;dRp=dQ@rr.T@T.T+Q@rr.T@dT.T
 dv=dE-(dRp@(Z-rot(X,r)@Z)-Rp@cross(X,rot(X,r)@Z)*dr)*A('.014')
 aim=np.array([A('.016'),A(0),A('-.005')],object)*side
 X1=cross(n,x);dX1=cross(dn,x)+cross(n,dx)
 dW=dC+(dE-dC)*d['wheel_ratio']
 dA=dC+dx*d['caster_offset'][0]+dX1*d['caster_offset'][1]
 length=np.array([C@dC,D@dD,c@(dP-dC),dP0@(dP-dD),(E-C)@(dE-dC),dn@E+n@dE],object)
 # On the exact same-branch root U=I, U'=0 and hence Rp=I,dRp=0.
 # Zero inclusion is a consistency check on that algebraic identity.
 for name,val in [('plate rotation',Rp-I),('plate angular',dRp),('plate velocity',dv-aim),('original rows',length)]:
  zeros(val,name)
 material=[]
 for xi in w['material']:
  material.append(dv+dRp@xi)
 material=np.array(material,object)
 zeros(material-aim,'material tangent')
 return dict(original=enclosure(length),R=enclosure(Rp),dR=enclosure(dRp),dv=enclosure(dv),
    C_D_P_E_W_A=enclosure([dC,dD,dP,dE,dW,dA]),material_lower_upper_vertices=enclosure(material),
    material_v_residual_max=up(maxa(material-aim)),det=ln(det),per='unit s',recover='CP DP plane reciprocal basis')
def sobound(z,w,rep,i):
 d=z['des'];oc,od,ce,dp=[A(v) for v in d['lengths']];eta=A(d['row'][4])
 b=list(map(A,z['body']));R=rot(Z,b[4])@rot(Y,-b[3])@rot(X,b[2])
 O=np.array([b[0],b[1],b[5]])+R@Y*(A(d['track'])*(2*i-1)/2)
 # frozen coordinates, exact path in m
 v=np.array([A(w['k']*2*i)/1000,A(2*i-1)/8,A(400+(40-5*w['k'])*i)/8000])
 rest0=ball(z['rest'][i]);source,rest_error=analytic_rest(z,i)
 rr=rest0+ball(np.zeros((3,3)),2e-12)
 chk(maxa(rest0.T@rest0-I)<1e-12 and np.linalg.det(mid(rest0))>.99,'REST')
 # fixed center only. Bound signed charts from archived intermediate residuals.
 l=w['steps'][-1];s=l['sel'];t=ball(s['target'][i]);Y0=t-O
 rad=A('1e-5');de=vnorm(Y0);a=Y0/de
 bc=X-a*(X@a);c0=vnorm(bc);b0=bc/c0
 k=1/(de-rad);Lbc=2*k/(c0-2*k*rad)
 un=vnorm(cross(a,X))-k*rad
 chk(un>.35 and c0-2*k*rad>.35,'axis')
 # Neutral CPE x = ((de-along)*a - sign*h*b0)/ce
 def xc(dist,b,c):return (dist+(b*b-c*c)/dist)/2
 def dx(dist,b,c):return (1+mag(b*b-c*c)/dist**2)/2
 x=xc(de,oc,ce);Lx=dx(de-rad,oc,ce)
 h=(oc*oc-x*x).sqrt();hc=(oc*oc-(mag(x)+Lx*rad)**2).sqrt()
 chk(hc>1e-6,'C triangle')
 Lc=Lx*(1+oc/hc)+oc*(k+Lbc)
 eps=int(np.sign(l['init']['Q'][i][:,1]@l['init']['chart'][i]))
 neutralX=(a*(de-x)-b0*(h*d['side'][0]))/ce;neutralY=cross(a,b0)*eps
 neutral=np.stack([neutralX,neutralY,cross(neutralX,neutralY)],1)
 chk(maxa(neutral-ball(l['init']['Q'][i]))<1e-10,'neutral frame')
 Lxaxis=(1+Lc)/ce;Ly=k+Lbc
 L0=sum(mag(rr[1,j])*L for j,L in enumerate([Lxaxis,Ly,Lxaxis+Ly]))
 vec=neutral@rr.T@Y;con=(X@a)*(a@vec);cos=X@vec-con;sin=X@cross(a,vec)
 Lcon=2*k+L0;Lcos=Lcon+L0;Lsin=k+L0
 amp=(cos*cos+sin*sin).sqrt();amp0=amp-(Lcos+Lsin)*rad
 fmin=(amp0**2-(mag(con)+Lcon*rad)**2).sqrt()
 chk(amp0>1e-10 and fmin>0,'Rodrigues')
 ang=A.atan2(sin,cos);dd=(-con/amp).acos();Lpsi=(Lcon+Lcos+Lsin)/fmin
 # separate both roots in original chart, permitting one 2pi offset
 rec=l['harmonic'][i];roots=[]
 for j,r in enumerate([ang+dd,ang-dd]):
  r-=2*A.pi()*round((float(r)-rec[4][j])/(2*math.pi))
  chk(mag(r-rec[4][j])<1e-9,'Rodrigues phase')
  roots.append(r)
  chk(yaw_lift_ok(r,Lpsi*rad,j==rec[5]),'yaw chart or periodic exclusion')
 psi=roots[rec[5]]
 Q=rot(a,psi)@neutral
 LQ=Lpsi+5*k
 Lr=(LQ+L0)
 M=Q@rr.T
 r=A.atan2(M[2,1],M[1,1]);p=A.atan2(M[0,2],M[0,0])
 chart=(M[2,1]**2+M[1,1]**2).sqrt()-Lr*rad
 chk(chart>.8 and M[1,1]>Lr*rad and M[0,0]>(LQ+2*(Lxaxis+Ly))*rad,'Euler')
 Lr/=chart
 Lp=(LQ+2*(Lxaxis+Ly))/(M[0,0]-(LQ+2*(Lxaxis+Ly))*rad)
 kappa=A('.014')*Lr
 chk(kappa<1,'contraction')
 eupdate=v+(Z-rot(X,r)@Z)*A('.014')
 delta=ball(l['next'][i])-t
 evalerr=3*maxa(eupdate-ball(l['next'][i]))+A('1e-9')
 rho=vnorm(delta)+evalerr
 chk(rho+kappa*rad<=rad,'self-map')
 err=rho/(1-kappa)
 # center plus derivative enclosure on whole closed ball
 Lb=Lbc+LQ;Ln=Ly+LQ
 LC=Lx*(1+oc/hc)+oc*(k+Lb)
 LP=(1-eta)*LC+eta
 Cc=Y0-Q[:,0]*ce
 P=Cc*(1-eta)+eta*Y0
 pl=vnorm(P);pl0=pl-LP*rad
 chk(pl0>0,'P')
 xd=xc(pl,od,dp);Ld=dx(pl0,od,dp)*LP
 hd=(od**2-(mag(xd)+Ld*rad)**2).sqrt()
 chk(hd>1e-6,'D triangle')
 LD=Ld*(1+od/hd)+od*(Ln+2*LP/pl0)
 n=-Q[:,1]
 chk(-n@R[:,1]>Ln*rad+1e-8,'signed normal')
 # branch signs of original marked inverse and forward
 D=P*(xd/pl)+cross(n*(-eps),P/pl)*(d['side'][1]*(od**2-xd**2).sqrt())
 chk(maxa(D+O-ball(s['xyz'][i,1]))<1e-9,'D branch identity')
 aC=ball(mid(Cc),up(maxa(Cc-ball(mid(Cc)))+LC*rad))
 aD=ball(mid(D),up(maxa(D-ball(mid(D)))+LD*rad))
 aP=aC*(1-eta)+(Y0+ball([0,0,0],up(rad)))*eta
 m=cross(aC/oc,aD/od);norm=vnorm(m);plane=m*rep['sg']/norm
 chk(norm>1e-6 and abs(m@R[:,1])>1e-10 and plane@R[:,1]<-1e-8,'plane')
 sigroot=cross(aD-aC,aP-aC)@plane*d['side'][2]
 chk(sigroot>A('1e-10') and sigroot**2>vnorm(aD-aC)**2*A('1e-9'),'P root')
 sine=sigroot/(ce*eta*dp)
 chk(sine>.012 and sine/3>1e-8,'lower transmission')
 ub=[]
 for u,len0,L in [(Cc,oc,LC),(D,od,LD)]:
  v0=R.T@u/len0
  phi=A.atan2(v0[0],-v0[2]); theta=v0[1].acos()
  chk(-v0[2]>L*rad/len0 or abs(v0[0])>L*rad/len0,'ray pole')
  chk(abs(theta-A.pi()/2)+L*rad/len0<A.pi()*11/180,'ray chart')
  ub.extend([phi+A(0,up(L*err/(len0*(A.pi()*11/180).cos()))),theta+A(0,up(L*err/len0))])
 ub.extend([r+A(0,up(Lr*err)),p+A(0,up(Lp*err))])
 chk(maxa(np.array(ub)-ball(rep['u']))<.001,'local angle branch')
 JH,U=Hcolumns(ub,v-O,R,rr,d,rep['sg'],i)
 chk(maxa(U-I)<.1,'Log chart')
 J=JH[:,:6];Hs=JH[:,6]
 M0=ball(rep['Y']);F=ball(rep['J']);kJ=inf(eye(6)-M0@F)+inf(abs(M0)@abs(J-F))
 chk(kJ<1,'inverse enclosure')
 mJ=inf(M0)/(1-kJ)
 du=ball(rep['du'])
 verr=mJ*maxa(J@du+Hs)
 chk(verr.is_finite(),'tangent')
 # Recover the reference-point velocities on the unprojected chain.
 dvbox=du+ball(np.zeros(6),up(verr))
 zeros(J@dvbox+Hs,'analytic tangent enclosure')
 poly=ball(z['seeds']['LR'[i]]['board_poly_m'])
 verts=[np.array([x,y,A(t)],object) for t in ('-.05','-.042') for x,y in poly]
 back=tangent_back(d,R,rr,ub,rep['sg'],dvbox,i,rep,dict(foot=v,origin=O,material=verts))
 E4=ball(l['next'][i]);El=ball(s['xyz'][i,3])
 reference=dict(E3=up(err),E4=up(kappa*err+evalerr),leg_end=up(err+vnorm(El-t)),observed_delta=enclosure(delta),
    ideal_to_returned=enclosure(eupdate-E4),self_map_slack=lo(rad-rho-kappa*rad))
 chk(abs(kappa)<1 and err<=rad,'fixed point enclosure')
 # T3 original spherical identities in native coordinates, separate from
 # projections onto world rays. Enclose derivatives of both pole constraints.
 poles=[];rates=[]

 # T3 interval blocks
 leg=[];blocks=[]
 for j,(alpha,beta,zero) in enumerate([(60,50,-70),(65,45,65)]):
  ph,th=ub[j*2:j*2+2];aa=A.pi()*alpha/180;bb=A.pi()*beta/180
  chk(abs(th-A.pi()/2)<=A.pi()/18,'theta')
  gains=[]
  for sg in [-1,1]:
   den=bb.sin()*th.sin()
   chk(abs(den)>1e-10,'sphere denominator')
   c=(-aa.cos()-sg*bb.cos()*th.cos())/den;c_ref=-aa.cos()/bb.sin()
   chk(1-c*c>1e-10 and abs(c_ref)<1,'sphere branch')
   gains.append((sg*bb.cos()+aa.cos()*th.cos())/(bb.sin()*th.sin()**2*(1-c*c).sqrt()))
   leg.append((ph-A.pi()*zero/180-c.acos()+c_ref.acos())*180/A.pi())
   dph,dth=dvbox[2*j:2*j+2];rate=dph+gains[-1]*dth;rates.append(rate)
   v1=np.array([ph.cos(),ph.sin()],object);v2=np.array([-ph.sin(),ph.cos()],object)
   pole=np.r_[sg*bb.cos(),(v1*c-v2*(1-c*c).sqrt())*bb.sin()]
   out=np.r_[th.cos(),v1*th.sin()]
   dout=np.r_[-th.sin()*dth,v1*(th.cos()*dth)+v2*(th.sin()*dph)]
   pair=[pole@out+aa.cos(),cross(X,pole)@out*rate+pole@dout]
   zeros(pair,'sphere tangent')
   poles.append(enclosure(pair))
  diff=abs(gains[0]-gains[1])
  chk(diff>1e-9 and diff/(2+sum(t*t for t in gains)).sqrt()>.001,'upper gain')
  blocks.append(enclosure(gains))
 return dict(kappa=up(kappa),reference_m=reference,rest_definition_error=rest_error,forward_box=back,leg_rates=enclosure(rates),poles=poles,velocity=enclosure(dvbox),J_residual=enclosure(eye(6)-M0@J),velocity_residual=enclosure(J@du+Hs),rho_m=up(rho),source_guard_m=1e-9,evaluation_m=up(evalerr),input_error_m=up(err),delta=mid(delta),ball_radius_m=1e-5,
  hmin=[lo(hc),lo(hd)],sine_min=lo(sine),yaw_derivative_min=lo(fmin),yaw_roots=enclosure(roots),yaw_drift=up(Lpsi*rad),yaw_kept=rec[5],chart_min=lo(chart),REST_inf=up(maxa(rest0.T@rest0-I)),
  kJ=up(kJ),inverse_max=up(mJ),velocity_error=up(verr),J_E=enclosure(J-F),Hs_E=enclosure(Hs-ball(rep['Hs'])),u=enclosure(ub),gains=blocks,leg=enclosure(leg),
  source_errors=[up(LC*err+maxa(Cc+O-ball(s['xyz'][i,0]))),up(LD*err+maxa(D+O-ball(s['xyz'][i,1]))),up(LP*err+maxa(P+O-ball(s['xyz'][i,2]))),up(err+maxa(Y0+O-ball(s['xyz'][i,3])))],
  normal_error=up(Ln*err+maxa(n-ball(s['n'][i]))),crank_chart_error=up(maxa(np.array(ub[-2:])-ball(rep['u'][-2:]))),Log_chart=up(maxa(U-I)))
def nproof(z,w,m,i):
 side='LR'[i];g=z['seeds'][side];n=w['N'][i];core=n['core'];sg=1-2*i
 r,p=[A(float(q),m['crank_chart_error']) for q in w['steps'][-1]['ankle'][i,:2]]
 chk(abs(r)<A.pi()/6 and abs(p)<A.pi()*110/180,'ankle')
 Ry=rot(Y,-p);Rx=rot(X,-r);d=A('.014')
 rows=[];B=[];angles=[];swept=[];station=[]
 chk(list(g['branch'])==[1,1] and list(g['axis_sign'])==[sg,-sg],'N16 branch')
 def from_bounds(x):
  a,b=map(A,x)
  return (a+b)/2+A(0,up((b-a)/2))
 dr,dp=[from_bounds(x) for x in m['velocity'][4:]]
 dq=np.array([dp,sg*dr],object)
 for j in range(2):
  pt=Ry@(Rx@(ball(g['sole_points'][j],1e-16)-Z*d)+Z*d)
  o=ball(g['o'][j],2e-14);e=ball(g['e'][j],2e-14);axis=ball(g['a'][j],2e-14)
  v=cross(axis,e);L=A(float(g['L'][j]),2e-14)
  delta=pt-o;U=delta@e;V=delta@v;K=(delta@delta+A('.024')**2-L*L)/2
  mass=U*U+V*V
  chk(mass>1e-27 and mass-K*K>0,'crank roots')
  alpha=(K/mass.sqrt()).acos()
  arg=A.atan2(V,U)
  t=arg-alpha
  tr=float(core['theta_rad'][j])
  turns=round((float(t)-tr)/(2*math.pi))
  t-=2*turns*A.pi()
  alt=arg+alpha;other=float(core['branch_roots_rad'][j,1])
  alt_turn=round((float(alt)-other)/(2*math.pi))
  alt-=2*alt_turn*A.pi()
  chk(abs(alt)<A.pi() and mag(alt-other)<.01,'other crank branch')
  chk(abs(t)<A.pi() and mag(t-tr)<.01,'WRAP')
  crank=e*t.cos()+v*t.sin()
  pin=o+crank
  vec=pt-pin
  dj=vec/L
  row=[dj@cross(-Y,pt),dj@cross(-(Ry@X)*sg,pt-Ry@Z*d)]
  bj=dj@cross(axis,crank)
  rows.append(row);B.append(bj)
  chk(abs(bj)>A('1e-11'),'N16 signed gain')
  da=(np.array(row,object)@dq)/bj
  deye=cross(-Y,pt)*dp-cross(Ry@X,pt-Ry@Z*d)*dr
  dcr=cross(axis,crank)*da
  tangent=np.array([vec@(deye-dcr),crank@dcr],object)
  zeros(tangent,'N16 tangent')
  angles.append(dict(pole_rates=enclosure(tangent),tip_v=enclosure(deye),pin_v=enclosure(dcr),physical_rate=ln(da*int(g['axis_sign'][j])),UVK=enclosure([U,V,K]),ratio=ln(K/mass.sqrt()),arg=ln(arg),unwrapped=ln(arg-alpha),other=ln(alt),other_turn=alt_turn,physical_deg=ln(t*(180*int(g['axis_sign'][j]))/A.pi()),circle_mass=ln(mass),disc=ln(mass-K*K),turn=turns,separation_min=lo(2*min(alpha.lower(),(A.pi()-alpha).lower())),B=ln(bj)))
  swept.extend([maxa(pt-ball(core['p_m'][j])),maxa(pin-ball(core['c_m'][j]))])
  # signed half-space for all t in the axial segment if projection becomes active
  outward=1 if (g['o'][j]-g['center'])@g['aw']>0 else -1
  base=ball(g['neutral_joints']['W'],1e-10);ax=ball(g['aw'],1e-11)
  mn=min(((v0-base)@ax*outward).lower() for v0 in (pt,pin))
  station.append(lo(mn-A('.01825')))
 A0=np.array(rows,dtype=object)
 amin=abs(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0])/vnorm(A0.flatten())
 chk(amin>1e-11 and min(abs(v0).lower() for v0 in B)>1e-11,'transmission')
 delta=float(np.max(abs(core['residual_m'])))
 pw=float(np.max(abs(n['power']['motor_power_W']-n['power']['ankle_power_W'])))
 chk(delta+1e-11<=1e-6 and pw+1e-10<=1e-8,'rod/power')
 chk(min(station)>0,'side projection enclosure')
 return dict(cranks=angles,side_whole_rod_m=station,point_guard_m=up(2*max(swept)+A('1e-10')),A_smin=lo(amin),A=enclosure(A0),power_residual=pw,rod_residual=delta)
def proxy_check(z,w,i,allm,alln):
 m=allm[i];d=z['des'];l=w['steps'][-1];v=l['sel']
 n=v['n'][i];xyz=v['xyz'][i]
 ng=m['normal_error']*2;err=max(m['source_errors'])*2+1e-9
 wh=[]
 for j,st in enumerate([[-.014,.014],[-.020,-.012,.012,.020]]):
  off=err*(1 if j==0 else 1+2*sum(abs(x) for x in d['caster_offset'])/d['lengths'][2])+ng*sum(abs(x) for x in d['caster_offset'])
  nz=A(float(n[2]),ng)
  radius=A(float(d['radius' if j==0 else 'aux_radius']),1e-14)
  center=A(float(xyz[4+j,2]),off+1e-9)
  chk(abs(nz)<1,'wheel')
  bands=[center+nz*A(str(t))-radius*(1-nz*nz).sqrt() for t in st]
  chk(all(y>5e-5 for y in bands),'wheel gap')
  shell=A('.038') if j==0 else A('.012')
  hz=center-abs(nz)*A('.01825' if j==0 else '.020')-shell*(1-nz*nz).sqrt()
  chk(hz>5e-5,'hub')
  wh.append([ln(y) for y in bands]+[ln(hz)])
 chk(np.min(xyz[:3,2])-err>.007-5e-5,'CDP')
 space=w['N'][i]['space']
 # signed-distance perturbation incl 2 moving legs and board rotation, in mm
 e=max(max(x['source_errors']) for x in allm)
 da=max(x['crank_chart_error'] for x in allm)
 p=max(x['point_guard_m'] for x in alln)
 gap=up(A('1000')*(8*A(e)+12*A(da)+4*A(p)+A('1e-8')))
 chk(not any(x['solid_proxy_witness'] for x in space['axis_hits']),'proxy hit')
 chk(space['min_side_mm'] is None or space['min_side_mm']>0,'proxy side')
 risk=[];tied=[]
 for x in space['by_pair_axis']:
  dist=x['signed_sample_mm']
  ambiguous_min=x['second_mm']<=dist+2*gap
  if ambiguous_min:tied.append([x['rod'],x['piece'],x['obstacle'],dist,x['second_mm'],dist+2*gap])
  if dist-gap>=-1e-5:continue
  if x['piece']=='曲柄中心线' or dist-gap < -11.9:
   risk.append([x['rod'],x['obstacle'],dist,'axis'])
  else:
   if x['tube_min_mm']>dist+2*gap:continue
   if ambiguous_min:
    risk.append([x['rod'],x['obstacle'],dist,'ring candidate tie'])
    continue
   axial=x['sample_t']*z['seeds']['LR'[i]]['L'][x['rod']-1]
   nearest=min(axial,z['seeds']['LR'[i]]['L'][x['rod']-1]-axial)
   if nearest>=.048-1e-12 and ('ring_min_m' not in x or 1000*x['ring_min_m']<=gap*2-1e-5 or abs(abs(x['orientation_axis'])-.99)<gap*.02):
    risk.append([x['rod'],x['obstacle'],dist,'ring'])
 return dict(wheel_edges_m=wh,tie_bounds=tied,axis_guard_mm=gap,ambiguous=risk,side=space['min_side_mm'],link_z_lower=np.min(xyz[:3,2])-err)
@native('bound')
def bound(z,w,report):
 __import__('ports').enter(locals())
 issues=[];k=w['k'];a=w['angles']
 m=[];ns=[];pr=[];windows=[]
 for i,t in enumerate(report['legs']):
  chk(abs(w['steps'][-1]['ankle'][i,2])<1e-9 and w['steps'][-1]['closure']<=5e-5,'closure')
  for b in w['steps']:
   for item in [b['init'],b['sel']]:
    info=item['inverse'][i];fwd=info['forward'];sign=int(z['des']['side'][2])
    chk(fwd[1]>1e-9 and sign*fwd[2]>1e-10 and sign*info['p_root']>1e-10,'original forward')
    chk(min(info['c1'][2],info['c2'][2])>0 and abs(item['n'][i]@w['R'][:,1])>1e-8,'original branch')
   chk(abs(b['ankle'][i,2])<1e-9 and max(abs(b['ankle'][i,:2]))<1.55,'original Euler')
   h=b['harmonic'][i]
   chk(sum(abs(v)<=.75 for v in h[4])==1 and abs(h[4][h[5]])<=.75,'original yaw root')
   chk(abs(h[3])-abs(h[0])>1e-6 and min(abs(abs(v)-.75) for v in h[4])>1e-6,'harmonic separation')
  for name in ('angular_matrix','material_error','rod','original','proportion','poles'):
   chk(np.max(abs(np.array(t['forward'][name])))<1e-9,'tangent '+name)
  x=sobound(z,w,t,i)
  m.append(x)
  save('ball'+str(i),x)
  y=nproof(z,w,x,i)
  ns.append(y)
  save('crank'+str(i),y)
  for u,(l,r) in enumerate(x['leg']):
   chk(l-.000001<=a[4*i+u]<=r+.000001,'lifted relative angle')
   row={'axis':'LR'[i]+'_M'+str(u+1),'raw':a[4*i+u],'deg':[l,r]}
   for w0 in (49,50,51):
    row[str(w0)]=[math.nextafter(w0-max(abs(l),abs(r)),-math.inf),math.nextafter(w0-(min(abs(l),abs(r)) if l*r>0 else 0),math.inf)]
   windows.append(row)
   if row['51'][0]<0:issues.append([row['axis'],'51 violation' if row['51'][1]<0 else '51 unresolved'])
 for i in range(2):
  pr.append(proxy_check(z,w,i,m,ns))
  if pr[-1]['ambiguous']:issues.append(['LR'[i],pr[-1]['ambiguous']])
 reg={}
 if k in (0,8):
  orig=z['ends']['F'+str(k//8)]
  reg=dict(leg=max(abs(a[:8]-orig['axes'][:8])),n16=max(abs(a[8:]-orig['axes'][8:])),theta=np.max(abs(w['theta']-orig['theta'])),position=np.max(abs(w['steps'][-1]['sel']['xyz']-orig['points'])),plate=np.max(abs(np.array(w['plates'])-orig['plates'])))
  chk(max(reg['leg'],reg['theta'])<=(1e-6 if k else 1e-7) and reg['n16']<=1e-6 and max(reg['position'],reg['plate'])<=1e-7,'endpoint reuse identity')
 for ref in z['refs']:
  chk(max(abs(np.ravel(ref['body_translation_mm'])))<=20 and np.max(np.abs(np.rad2deg(ref['body_rotvec_rad'])))<=3,'body window')
 worst=min(w['51'][1] for w in windows)
 tight=[row['axis'] for row in windows if row['51'][0]<=worst]
 return dict(tight=tight,passed=not issues,issues=issues,protected=m,transmission=ns,windows=windows,geometry=pr,regression=reg,
    historical_first_50=next((x['axis'] for x in windows if abs(x['raw'])>50),None),
    foot_lower_mm=[0,5*(8-k)/8],translation_change_mm=[2*k,0,-5*k/8],plate='horizontal analytic entire retained stock, z=-50..-42 mm relative. no loads')
