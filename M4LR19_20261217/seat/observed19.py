"""J17 matched flanks comparison. Derived from L15 end15.py. Thread mesh replaces rings. Free slip only."""
from thread.flank15 import shape,mesh
from hub.joint14 import *

def flex(x,t,geo,modulus):
    a=np.minimum.outer(x,t)
    b=np.maximum.outer(x,t)
    return a*a*(3*b-a)/(6*modulus*I(*geo))+a/(.9*modulus/2.6*A(*geo))

@lru_cache(None)
def beam(L,count,Et,stick):
    x=(np.arange(count)+.5)*(L-.45)/count
    n=len(x);m=2*n+2
    B=np.zeros((n+1,n+1))
    for geo,modulus in [(shaft,E),(tube,Et)]:
        B[:-1,:-1]+=flex(x,x,geo,modulus)
        B[-1,:-1]+=L*x*x/(2*modulus*I(*geo))
        B[-1,-1]+=L**3/(modulus*I(*geo))
    B[-1,-1]+=L**2*(rot14+.45/E*(1/I(*tip)-1/I(*shaft)))
    B[:-1,-1]=B[-1,:-1]
    X=np.kron(np.vstack([np.c_[np.ones(n),x/L],[0,1]]),np.eye(2))
    J=np.zeros((m,m+6))
    J[:,:m]=np.eye(m)
    J[:,m:m+4]=X
    W=np.kron(np.linalg.inv(B),np.eye(2))
    assert np.linalg.eigvalsh(W).min()>0
    return x,B,J,W

def calc(key,F,P0,Et,settle=0.,phase=0,lead=0.,imposed=None,edge=0,n=48,nr=6,nt=144,record=None,stick=False,ng=24,design='T',spring=0.,offset=(0.,0.)):
    assert not stick
    kt=50000.
    a,b=(65.42,81.95) if key[0]=='L' else (65.95,81.42)
    L=b-a;h=(L-.45)/n;K=50000.;g=.01;k=50000.
    q,w=leggauss(ng)
    t=b-73-7*q
    f=7*w[:,None]*(F[1:3]/14+np.outer(84*q/14**3,[F[5],-F[4]]))
    M=t@f
    x,B,J0,W=beam(L,n,Et,stick)
    count=n;n=len(x)
    wh=np.full(n,K*h);wh[count:]=0
    J=np.pad(J0,((0,0),(0,5)))
    m=2*n+2
    e=np.vstack([flex(x,t,tube,Et)@f,L*t**2@f/(2*Et*I(*tube))]).ravel()
    y,da=ring(nr,nt)
    yc,dc,rc,kc=y,da,7.,k
    if design in ('S','N','I'):
        lo,rc=(6.09,6.92) if design=='N' else (6.05,6.95)
        xi,wi=leggauss(nr)
        radius=lo+(1+xi)*(rc-lo)/2
        angles=(np.arange(nt)+.5)*2*np.pi/nt
        yc=(radius[:,None,None]*np.c_[np.cos(angles),np.sin(angles)]).reshape(-1,2)
        dc=np.repeat(np.pi*radius*wi*(rc-lo)/nt,nt)
        kc=k if design=='I' else k*.5
    # Independent local compression in parallel over circumference gives tilt as well.
    kc=1/(1/kc+spring*1e-6*dc.sum())
    zeta=shape("C",edge)
    # Full root on both members, axial projection to taper and trial internal cutter tangent
    a,b,w,rb,R,r,Ri,dp=[zeta[k] for k in ['a','b','w','rb','R','r','Ri','d']]
    q=1/np.sqrt(3)
    zeta['L']=max(zeta['L'],a+.18*(rb-5.15)/(R-5.15)+.5/6,w*(5.51-Ri)/(5.51-r)+.5*11/16-dp+.01*q)
    zeta['U']=min(zeta['U'],b-w*(rb-5.15)/(R-5.15)-1/3,b-.215*(5.58-Ri)/(5.58-r)-dp-.5*3/16-.01*q)
    pts=mesh(zeta,nt=nt//2,nr=nr)
    j,zz,r,px,py,dA=pts.T
    ang=np.radians(phase)
    Y=np.c_[px*np.cos(ang)-py*np.sin(ang),px*np.sin(ang)+py*np.cos(ang)]
    trail=(j[:,None]>=np.arange(1,3)).astype(float)
    leadGap=.001*lead*(zz-zz.min())/.5
    # Fixed offset of the female thread, projected single flank plus change in helix azimuth.
    dx,dy=np.array(offset)*.001
    X0,Y0=Y.T
    dr=np.hypot(X0-dx,Y0-dy)-r
    dt=np.arctan2(Y0*dx-X0*dy,r*r-X0*dx-Y0*dy)
    leadGap=leadGap+dr/np.sqrt(3)+.5*dt/(2*np.pi)
    D=zeta['D']
    ca=L/(area*Et)+((L-.45)/A(*shaft)+1.03/A(*tip))/E
    if design in ('S','N','I'):ca+=.54/(E*dc.sum())-.36/(Et*area)
    C=ca+1/(k*area)+1/(kc*dc.sum())+1/(kt*dA.sum())
    delta=imposed-settle if imposed is not None else P0*C
    base=np.zeros((m+11,m+11));base[:m,:m]=W;base[-3:,-3:]=1/ca if imposed is not None else 0.
    base[m+6:m+8,m+6:m+8]=np.eye(2)/D
    load=np.zeros(m+11);load[m:m+4]=np.r_[f.sum(0),M/L];load[-3:]=delta/ca if imposed is not None else P0
    V=np.r_[m+4,m+5]
    faces=[
     (np.r_[m+2,m+3,m+8],np.c_[y/L,np.ones(len(y))],0.,da,k),
     (np.r_[m-2,m-1,m+2,m+3,V,m+9],np.c_[-yc/L,-yc/L,-yc/L,np.ones(len(yc))],-yc@e[-2:]/L,dc,kc),
     (np.r_[V,m+6,m+7,m+10],np.c_[Y/L,-trail,np.ones(len(Y))],-leadGap,dA,kt)]
    def state(v,full=False):
        d=(e+J@v).reshape(-1,2);r=norm(d[:-1],axis=1)
        a=np.maximum(0,r-g);zz=a/np.maximum(r,1e-30)
        u=base@v
        obj=.5*v@u-load@v+.5*(wh*a)@a
        rad=(wh*zz)[:,None]*d[:-1]
        if full:
            grad=u-load+J[:-2].T@rad.ravel();H=base.copy()
            unit=d[:-1]/np.maximum(r[:,None],1e-30)
            D=wh[:,None,None]*(zz[:,None,None]*np.eye(2)+(r>g)[:,None,None]*(1-zz)[:,None,None]*unit[:,:,None]*unit[:,None,:])
            ii=np.arange(n)*2
            for p in range(2):
                for l in range(2):H[ii+p,ii+l]+=D[:,p,l]
            tmp=(D@J[:2*n,m:m+4].reshape(n,2,4)).reshape(2*n,4)
            H[:2*n,m:m+4]+=tmp
            H[m:m+4,:2*n]+=tmp.T
            H[m:m+4,m:m+4]+=J[:2*n,m:m+4].T@tmp
        pressures=[]
        for ids,T,offset,ds,stiff in faces:
            comp=T@v[ids]+offset
            p=stiff*comp.clip(min=0)
            obj+=.5*(ds*p)@comp
            if full:
                pressures.append(p)
                grad[ids]+=T.T@(ds*p)
                H[np.ix_(ids,ids)]+=T.T@((stiff*ds*(comp>0))[:,None]*T)
        if full:return obj,grad,H,d,rad,pressures
        return obj
    v=np.zeros(m+11)
    v[-3:]=np.array([1/(area*k),1/(area*k),1/(kt*dA.sum())])*max(delta/C,1)
    for it in range(100):
        obj,grad,H,d,rad,p=state(v,True)

        if abs(grad).max()<1e-7:break
        reg=1e-5 if abs(grad).max()<.01 else 100.
        step=solve(H+np.eye(len(grad))*reg,-grad)
        descent=grad@step

        alpha=1.
        while state(v+alpha*step)>obj+1e-4*alpha*descent+1e-11:
            alpha*=.5
            assert alpha>1e-13
        v+=alpha*step
    else:raise RuntimeError((key,P0,it,grad.max()))
    chi=v[V]/L;phi=norm(chi)
    theta=np.array([v[m+2:m+4]/L,d[-1]/L+chi])
    p0,pc,pt=p
    if imposed is None:delta=P0*ca+v[-3:].sum()
    P=(delta-v[-3:].sum())/ca
    moments=[(p0*da)@y,-(pc*dc)@yc,-(pt*dA)@Y,np.zeros(2)]
    cr,cc,ct,cp=moments
    rr=np.zeros(2)
    checks=np.r_[P-np.array([p0@da,pc@dc,pt@dA]),rad.sum(0)+rr-f.sum(0),x@rad+cr+cc-M,cc-ct,v[m+6:m+8]/D-(pt*dA)@trail]
    chk=np.max(abs(checks));assert chk<2e-6
    kin=abs(v[:m].reshape(-1,2)+B@np.vstack([rad,cc/L])).max()
    assert kin<1e-9

    if record is not None:
        np.savez_compressed(record,x=x,rad=rad,displ=d[:-1],t=t,f=f,y=y,da=da,yc=yc,dc=dc,kc=kc,Y=Y,dA=dA,p0=p0,pc=pc,pt=pt,chi=chi,theta=theta,z=v[-3:],moments=moments,j=j,leadGap=leadGap,shrink=v[m+6:m+8],D=D,P=P,delta=delta,ca=ca,F=F)
    u=np.unique(np.r_[0,x,t,L-.45,L])
    ma=np.maximum(x-u[:,None],0)@rad+cc
    ms=np.maximum(t-u[:,None],0)@f-ma
    return dict(z0=v[-3],ux=theta[0,0],uy=theta[0,1],P0=P0,Et=Et,phase=phase,lead=lead,edge=edge,settle=settle,n=n,nr=nr,nt=nt,delta=delta,P=P,
      cap=norm(cc),root=norm(cr),peak=pt.max(),first=(dA*pt)[j==0].sum()/P,
      capSign_um=1e3*(v[-2]-rc*norm(theta[1])),rootSign_um=1e3*(v[-3]-7*norm(theta[0])),
      neck=P/A(*tip)+norm(cc)*5.15/I(*tip),tube_abs=P/area+norm(ms,axis=1).max()*7/I(*tube),
      rootPeak=p0.max(),capPeak=pc.max(),line=norm(rad,axis=1).max()/h,phi=phi*1000,zThr=v[-1],res=chk,kin=kin,it=it)

