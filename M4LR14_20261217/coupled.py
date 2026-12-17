"""J14C. Elastic shaft/sleeve kernel from hub. Added thread and two centering lands, no cross-pin force.
All lengths mm. theta is an axial gradient, χ = gradient at thread relative to cap."""
from hub.joint14 import *
@lru_cache(None)
def flank(nr,nt,N):
    r0=(11-5*np.sqrt(3)*.5/8)/2
    a,w=leggauss(nr);r=r0+(a+1)*(5.5-r0)/2
    ph=(np.arange(nt)+.5)*2*np.pi/nt
    y=(r[:,None,None]*np.c_[np.cos(ph),np.sin(ph)]).reshape(-1,2)
    da=np.repeat(w*r*(5.5-r0)/2*2*np.pi/nt*N,nt)
    assert abs(sum(da)-N*np.pi*(5.5**2-r0**2))<1e-9
    return y,da

def calc(key,F,P0,settle=0.,gap=.005,kt=50000.,kp=50000.,N=3,n=48,nr=6,nt=144,record=None,extraC=0.,span=2.30):
    a,b=(65.42,81.95) if key[0]=='L' else (65.95,81.42)
    L=b-a;h=(L-.16)/n;K=50000.;g=.01;k=50000.
    q,w=leggauss(24)
    t=b-73-7*q
    f=7*w[:,None]*(F[1:3]/14+np.outer(84*q/14**3,[F[5],-F[4]]))
    M=t@f
    x,B,J0,W=kernel(b,L,n,.16,rot14)
    J=np.pad(J0,((0,0),(0,3)))
    m=2*n+2
    e=np.vstack([shear(x,t,tube)@f,L*t**2@f/(2*E*I(*tube))]).ravel()
    y,da=ring(nr,nt);Y,dA=flank(nr,nt,N)
    ca=(L/area+(L-.16)/A(*shaft)+1.66/A(*tip))/E+extraC
    C=ca+2/(k*area)+1/(kt*dA.sum())
    delta=P0*C-settle
    base=np.zeros((m+9,m+9));base[:m,:m]=W;base[-3:,-3:]=1/ca
    load=np.zeros(m+9);load[m:m+4]=np.r_[f.sum(0),M/L];load[-3:]=delta/ca
    V=np.r_[m+4,m+5]
    faces=[
     (np.r_[m+2,m+3,m+6],np.c_[y/L,np.ones(len(y))],0.,da,k),
     (np.r_[m-2,m-1,m+2,m+3,V,m+7],np.c_[-y/L,-y/L,-y/L,np.ones(len(y))],-y@e[-2:]/L,da,k),
     (np.r_[V,m+8],np.c_[Y/L,np.ones(len(Y))],0.,dA,kt)]
    # Radial couple, pressure vs diametrally projected area. Free lateral translation.
    # land separation from CAD unless noted
    kr=kp*10.3/(1/.30+1/.70)
    def state(v,full=False):
        d=(e+J@v).reshape(-1,2);r=norm(d[:-1],axis=1)
        a=np.maximum(0,r-g);zz=a/np.maximum(r,1e-30)
        u=base@v
        obj=.5*v@u-load@v+.5*K*h*(a@a)
        rad=K*h*zz[:,None]*d[:-1]
        chi=v[V]/L;phi=norm(chi)
        ext=max(0.,span*phi-2*gap)
        obj+=.5*kr*ext**2
        if full:
            grad=u-load+J[:-2].T@rad.ravel();H=base.copy()
            if ext>0:
                ax=chi/phi;pp=np.outer(ax,ax)
                grad[V]+=kr*ext*span/L*ax
                H[np.ix_(V,V)]+=kr*(span/L)**2*(pp+ext/(span*phi)*(np.eye(2)-pp))
            unit=d[:-1]/np.maximum(r[:,None],1e-30)
            D=K*h*(zz[:,None,None]*np.eye(2)+(r>g)[:,None,None]*(1-zz)[:,None,None]*unit[:,:,None]*unit[:,None,:])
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
    v=np.zeros(m+9)
    v[-3:]=np.array([1/(area*k),1/(area*k),1/(kt*dA.sum())])*max(delta/C,1)
    for it in range(100):
        obj,grad,H,d,rad,p=state(v,True)
        if abs(grad).max()<1e-7:break
        reg=1e-5 if abs(grad).max()<.01 else 100.
        step=solve(H+np.eye(len(v))*reg,-grad)
        alpha=1.
        while state(v+alpha*step)>obj+1e-4*alpha*(grad@step)+1e-11:
            alpha*=.5
            assert alpha>1e-13
        v+=alpha*step
    else:raise RuntimeError((key,P0,it,grad.max()))
    chi=v[V]/L;phi=norm(chi);Q=kr*max(0.,span*phi-2*gap)
    theta=np.array([v[m+2:m+4]/L,d[-1]/L+chi])
    p0,pc,pt=p
    P=(delta-v[-3:].sum())/ca
    moments=[(p0*da)@y,-(pc*da)@y,-(pt*dA)@Y,-Q*span*chi/max(phi,1e-20)]
    cr,cc,ct,cp=moments
    checks=np.r_[P-np.array([p0@da,pc@da,pt@dA]),rad.sum(0)-f.sum(0),x@rad+cr+cc-M,cc-ct-cp]
    chk=np.max(abs(checks)); assert chk<2e-6
    faceOpen=np.maximum(0.,7*norm(theta,axis=1)-v[-3:-1])
    if record is not None:
        np.savez_compressed(record,x=x,rad=rad,displ=d[:-1],t=t,f=f,y=y,da=da,Y=Y,dA=dA,p0=p0,pc=pc,pt=pt,chi=chi,theta=theta,z=v[-3:],moments=moments)
    return dict(span=span,extraC=extraC,P0=P0,settle=settle,gap=gap,kt=kt,kp=kp,N=N,n=n,nr=nr,nt=nt,delta=delta,C=C,retained=max(0.,delta/C),P=P,
        root=norm(cr),cap=norm(cc),thread=norm(ct),pilot=norm(cp),share=norm(cp)/max(norm(cc),1e-12),
        Q=Q,pilotMean=Q/(10.3*.3),phi=phi*1000,critical_um=span*phi*500,
        zThr=v[-1],pThr=kt*max(0,v[-1]+phi*5.5),frac=(dA@(pt>0))/dA.sum(),
        rootOpen=faceOpen[0],capOpen=faceOpen[1],pRoot=k*max(0,v[-3]+7*norm(theta[0])),
        pCap=k*max(0,v[-2]+7*norm(theta[1])),line=norm(rad,axis=1).max()/h,
        neck=P/A(*tip)+norm(cc)*5.15/I(*tip),res=chk,it=it)
if __name__=='__main__':
    items=list(cases());levels=(500,1000,2000,2500,3000,4000)
    s=[]
    for b,F in items:
        focus=b['tag']=='RS'and b['key']=='LC'
        for p in levels:
            for g in (.005,.001,0.):
                a=calc(b['key'],F,p,gap=g,record=f'trace_{p}_{int(g*1000)}' if focus and p in (500,2000)else None)
                s.append({**b,**a})
                if focus:print(p,g,*[round(a[i],4) for i in ['P','cap','phi','Q','share','pThr','neck']])
    write('coupled',s)
    r=[]
    for b,F in items:
        for p in [1000,2000,3000,4000]:
            for u in [.002,.005]:
                r.append({**b,**calc(b['key'],F,p,settle=u)})
    write('settled',r)
    b,F=next((b,F)for b,F in items if b['key']=='LC' and b['tag']=='RS')
    r=[]
    for p in [500,2000,3000]:
        for g in [.005,.001,0.]:
            for kt in [10000.,50000.,200000.]:
                for N in (2,3):
                    for kp in ([10000.,50000.,200000.] if kt==50000 and N==3 else [50000.]):
                        r.append(calc('LC',F,p,gap=g,kt=kt,kp=kp,N=N))
    write('vary',r)
    write('grid',[calc('LC',F,p,n=n,nr=nr,nt=nt) for p in [500,2000] for n,nr,nt in [(24,3,72),(48,6,144),(96,12,288),(192,16,576)]])


