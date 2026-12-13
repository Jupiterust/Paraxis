"""G2 path parameter only. No imports from G1 code or additional configuration evaluation.
u = u_k + du_k*(s-k/8) + delta. H is the two lengths, plane and skew(U).
The last three rows are equivalent to the Log rows on trace(U)>-1 for the
exact SO(3) model. The derivative below is valid AWAY from the zero as well.
"""
from flint import arb as A,ctx
import math
import numpy as np
ctx.prec=192

def req(ok,msg):
    if not ok: raise ValueError(msg)
def arr(x):
    a=np.asarray(x)
    return np.array([A(float(t)) for t in a.flat],object).reshape(a.shape)
def up(x):
    v=math.nextafter(float(A(x).upper()),math.inf)
    req(math.isfinite(v),'upper bound')
    return v
def lo(x):
    v=math.nextafter(float(A(x).lower()),-math.inf)
    req(math.isfinite(v),'lower bound')
    return v
def pair(x):return [lo(x),up(x)]
def box(x):return [pair(e) for e in np.asarray(x).flat]
def inf(x):return max(sum(abs(v).upper() for v in row).upper() for row in x)
def mag(x):return max(abs(v).upper() for v in np.asarray(x).flat)
def skew(v):
    a,b,c=v;z=A(0)
    return np.array([[z,-c,b],[c,z,-a],[-b,a,z]],object)
def vee(U):
    return np.array([(U[j,k]-U[k,j])/2 for j,k in ((2,1),(0,2),(1,0))],object)
def cr(a,b):return skew(a)@b
def norm(v):
    q=v@v
    req(q>0,'vector norm')
    return q.sqrt()
def normalized(v):return v/norm(v)
def dn(q,n,dq):return (dq-n*(n@dq))/norm(q)
I=arr(np.eye(3))
I6=arr(np.eye(6))
X,Y,Z=I
def rot(a,t):
    L=skew(a)
    return I+L*t.sin()+(L@L)*(1-t.cos())
def ray(phi,th):
    s,c=th.sin(),th.cos()
    a,b=phi.sin(),phi.cos()
    return np.array([s*a,c,-s*b],object),np.array([s*b,A(0),s*a],object),np.array([c*a,-s,-c*b],object)
def frame(z,i):
    d=z['des'];b=arr(z['body'])
    R=rot(Z,b[4])@rot(Y,-b[3])@rot(X,b[2])
    O=b[[0,1,5]]+R@Y*(A(d['track'])*(2*i-1)/2)
    v=Y*(A(2*i-1)/8)+Z*(A(50+5*i)/1000)-O
    vs=(X*16-Z*5)*i/1000
    # Family includes the same ideal REST axes certified at all G1 anchors.
    rest=arr(z['rest'][i])+np.full((3,3),A(0,2e-12),object)
    return R,O,v,vs,rest,d
def evalH(fr,V,s,sg,jac):
    R,O,v,vs,rest,d=fr
    oc,od,ce,dp=map(A,d['lengths']);eta=A(d['row'][4]);offset=A('.014')
    a,b,c,f,r,p=V
    q,qa,qb=ray(a,b);u,uc,uf=ray(c,f)
    q=R@q;u=R@u
    m=cr(q,u);req(norm(m)>A('1e-6') and abs(m@R[:,1])>A('1e-10'),'plane pole')
    n=normalized(m)*sg;req(n@R[:,1]<A('-1e-8'),'plane orientation')
    C=q*oc;D=u*od
    Rx=rot(X,r);T=Rx@rot(Y,p)
    E=v+vs*s+(Z-Rx@Z)*offset
    l=E-C;P=C+l*eta;h=P-D;g=n@E
    # c_projected = l - n*g because n.C=0 identically.
    proj=l-n*g;x=normalized(proj)
    Q=np.stack([x,-n,-cr(x,n)],1)
    U=T.T@Q@rest.T;tr=np.trace(U)
    req(tr>0,'rotation chart')
    H=np.array([(l@l-ce*ce)/(ce*ce),(h@h-dp*dp)/(ce*ce),g/ce,*vee(U)],object)
    if not jac:return H
    J=[]
    for da,db,dc,df,dr,dt,ds in arr(np.eye(7)):
        dq=R@(qa*da+qb*db);du=R@(uc*dc+uf*df)
        nn=dn(m,n,cr(dq,u)+cr(q,du))*sg
        dE=vs*ds-cr(X,Rx@Z)*(offset*dr)
        dl=dE-dq*oc;dh=dq*oc+dl*eta-du*od
        dg=n@dE+nn@E
        dx=dn(proj,x,dl-n*dg-nn*g)
        dQ=np.stack([dx,-nn,-cr(dx,n)-cr(x,nn)],1)
        dT=skew(X)@T*dr+T@skew(Y)*dt
        dU=(dT.T@Q+T.T@dQ)@rest.T
        J.append([2*(l@dl)/(ce*ce),2*(h@dh)/(ce*ce),dg/ce,*vee(dU)])
    W=C+l*d['wheel_ratio']
    A0=C+x*d['caster_offset'][0]+cr(n,x)*d['caster_offset'][1]
    return H,np.array(J,object).T,np.stack([C,D,P,E,W,A0]),n,tr
def check_chart(fr,V,xyz,n):
    R,O,v,vs,rest,d=fr
    oc,od,ce,dp=map(A,d['lengths']);eta=A(d['row'][4]);cp=eta*ce
    C,D,P,E,W,A0=xyz
    signs=list(map(int,d['side']));req(signs==[-1,1,-1],'branch key')
    a,b,c,f,r,p=V
    req(abs(a)<A.pi() and abs(c)<A.pi() and abs(b-A.pi()/2)<=A.pi()/18 and
        abs(f-A.pi()/2)<=A.pi()/18 and abs(r)<=A.pi()/6 and abs(p)<A.pi()/2,'lifted angle chart')
    def circle(V0,V1,b,c,sg):
        length=norm(V0)
        along=(length*length+b*b-c*c)/(length*2)
        h2=b*b-along*along
        req(h2>A('1e-12'),'intersection height')
        orient=cr(V0,V1)@n*sg
        req(orient>A('1e-10'),'circle orientation')
        return along,h2.sqrt(),[pair(length),pair(h2),pair(orient)]
    along,h,first=circle(E,C,oc,ce,signs[0])
    _,_,second=circle(P,D,od,dp,signs[1])
    _,_,third=circle(D-C,P-C,cp,dp,signs[2])
    req(third[1][0]>1e-9,'P forward')
    gap=(cr(D-C,P-C)@n*signs[2])/(cp*dp)
    req(gap>A('.012'),'lower transmission')
    # Neutral and selected circle planes are related by rotation about OE.
    # Verify both align to the physical normal n (never assume mirrored sign).
    axis=normalized(E);t=X-axis*(axis@X);den=norm(t)
    req(den>A('.35'),'OE pole')
    t=t/den;n0=cr(axis,t)
    req(n0@R[:,1]<A('-1e-8'),'neutral normal')
    cs=n@n0;sn=axis@cr(n0,n)
    req(cs>0,'Rodrigues lift')
    psi=A.atan2(sn,cs)
    lim=A('.75')
    req(abs(psi)<lim,'Rodrigues chart')
    x0=(axis*(norm(E)-along)-t*(h*signs[0]))/ce
    neutral=np.stack([x0,-n0,-cr(x0,n0)],1)
    w=neutral@rest.T@Y
    h0=(X@axis)*(axis@w);hc=X@w-h0;hs=X@cr(axis,w)
    amp2=hc*hc+hs*hs
    req(amp2>A('1e-20') and amp2-h0*h0>0,'yaw branch')
    # f increases on the whole permitted chart. No reduction at +/-pi.
    slope=hs*lim.cos()-abs(hc)*lim.sin()
    left=h0+hc*lim.cos()-hs*lim.sin();right=h0+hc*lim.cos()+hs*lim.sin()
    req(hs>0 and slope>0 and left<0 and right>0,'yaw uniqueness')
    # At exact closure Q = Rot(axis,psi) @ neutral by circle identity.
    # The rotation equations imply e_x.T Q REST.T e_y = 0.
    residual=h0+hc*psi.cos()+hs*psi.sin()
    req(residual.lower()<=0 and residual.upper()>=0,'yaw consistency')
    phi=A.atan2(hs,hc);off=(-h0/amp2.sqrt()).acos()
    selected=phi-off;other=phi+off
    req(abs(selected)<lim and other>lim and other<2*A.pi()-lim,'yaw periodic exclusion')
    req(selected.overlaps(psi),'yaw identification')
    return dict(circle_distance_h2_signed=[first,second,third],P_sine=pair(gap),axis_projection=pair(den),
        yaw_lift=pair(psi),yaw_selected=pair(selected),yaw_other_lift=pair(other),
        yaw_slope_min=lo(slope),yaw_oblique=[pair(h0),pair(hc),pair(hs)],pitch_cos=pair(p.cos()))
def hull(x,y):return np.array([a.union(b) for a,b in zip(x,y)],object)
def at(g,s):return g['u0']+g['slope']*(A(s)-g['sk'])+g['corr']
def single(z,i,s,x,y,g):
    fr=frame(z,i)
    req(all(a.overlaps(b) for a,b in zip(x,y)),'separated junction')
    v=hull(x,y)
    _,D,_,_,tr=evalH(fr,v,A(s),g['sg'],True)
    k=inf(I6-g['Y']@D[:,:6])
    req(k<1,'junction injectivity')
    return dict(s=s,merged=box(v),inj=up(k),trace=pair(tr),side=i)
def join(z,previous,current,i,s):
    req(previous['hi']==s==current['lo'] and previous['sg']==current['sg'],'junction key')
    return single(z,i,s,at(previous,s),at(current,s),current)
def anchor(z,state,B,i,s):
    req(state['lo']<=s<=state['hi'] and B['passed'],'G1 identity')
    b=np.array([A(a).union(A(t)) for a,t in B['protected'][i]['u']],object)
    return single(z,i,s,at(state,s),b,state)
def prove(z,W,T,B,i,k,lo,hi):
    req(ctx.prec==192 and W['k']==k and B['passed'] and 0<=lo<hi<=1,'source')
    fr=frame(z,i);R,O=fr[:2];g=T['legs'][i]
    sg=int(g['sg']);req(sg==1,'signed chart')
    sk=A(k)/8;u=arr(g['u']);du=arr(g['du']);Y0=arr(g['Y'])
    S=A(lo).union(A(hi));mid=(A(lo)+A(hi))/2
    um=u+du*(mid-sk);us=u+du*(S-sk)
    # Delta box with exact dyadic radius; no correction iterations.
    rad=A(1)/2**22+A(i)*((A(hi)-A(lo))**2/16+(mid-sk)**2/256)
    Xdelta=np.array([A(0,up(rad)) for _ in range(6)],object)
    state=us+Xdelta
    H,D,_,_,tr=evalH(fr,state,S,sg,True)
    M=I6-Y0@D[:,:6];kn=inf(M)
    req(kn<1,'contraction')
    # Enclose H(pred(s),s) by centered mean value, preserving dependence on s.
    F0=evalH(fr,um,mid,sg,False)
    DF=D[:,:6]@du+D[:,6]
    correction=-(Y0@F0)-(Y0@DF)*(S-mid)+M@Xdelta
    req(mag(correction)<rad,'inclusion')
    V=us+correction
    residual,J,xyz,n,tr2=evalH(fr,V,S,sg,True)
    req(all(a.lower()<=0 and a.upper()>=0 for a in residual),'root consistency')
    chart=check_chart(fr,V,xyz,n)
    cert=dict(side=i,k=k,lo=lo,hi=hi,X=box(state),K=box(V),delta_X=box(Xdelta),delta_K=box(correction),
        rad=pair(rad),contraction=up(kn),slack=-up(mag(correction)-rad),
        anchor_u=g['u'],anchor_du=g['du'],preconditioner=g['Y'],plane_sign=sg,
        mid_residual=box(F0),path_derivative=box(DF),trace=pair(tr),root_trace=pair(tr2),chart=chart)
    out=dict(u=V,R=R,O=O,xyz=xyz+O,n=n,cert=cert,Y=Y0,u0=u,slope=du,sk=sk,corr=correction,sg=sg,lo=lo,hi=hi)
    if lo<=k/8<=hi:cert['G1']=anchor(z,out,B,i,k/8)
    return out
