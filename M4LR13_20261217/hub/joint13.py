"""J3 transverse response. Units N, mm, rad. Run from hub/ with ../env.ps1."""
import csv
from pathlib import Path
from functools import lru_cache
import numpy as np
from numpy.linalg import norm, solve
from numpy.polynomial.legendre import leggauss

root=Path("E:/Paraxis")
E=210000.
A=lambda d,i: np.pi*(d*d-i*i)/4
I=lambda d,i: np.pi*(d**4-i**4)/64
shaft=(12,8)
tube=(14,12.02)
R=7.
ri=6.01
area=A(*tube)

def read(file):
    with open(file,encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write(file,rows):
    with open(file+".csv","w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def cases():
    for row in read(root/"M4LR11_20261217"/"shaft.csv"):
        tag,key=row['tag'],row['key']
        if tag not in ('RN','RS','RE','RF','edge14','edge41'):continue
        z=np.load(root/"M4LR10_20261217"/(tag+".npz"))
        i=2*['LC','LD','RC','RD'].index(key)+1
        j,=np.flatnonzero((z['ix']==int(row['ix']))&(z['flip']==float(row['flip'])))
        yield dict(tag=tag,key=key,ix=int(row['ix']),flip=float(row['flip']),i=i,j=j),z['w'][i,:,j]

def shear(x,t,geo):
    a=np.minimum.outer(x,t)
    b=np.maximum.outer(x,t)
    return a*a*(3*b-a)/(6*E*I(*geo))+a/(.9*E/2.6*A(*geo))

@lru_cache(None)
def ring(nr,nt):
    a,w=leggauss(nr)
    r=ri+(a+1)*(R-ri)/2
    theta=(np.arange(nt)+.5)*2*np.pi/nt
    y=(r[:,None,None]*np.stack([np.cos(theta),np.sin(theta)],axis=1)).reshape(-1,2)
    areas=np.repeat(r*w*(R-ri)/2*(2*np.pi/nt),nt)
    assert abs(areas.sum()-area)<1e-11
    return y,areas

@lru_cache(None)
def kernel(b,L,n,relief,rot):
    x=(np.arange(n)+.5)*(L-relief)/n
    m=2*n+2
    # Last component L*relative section rotation is work conjugate to cap couple/L.
    B=np.zeros((n+1,n+1))
    for geo in (shaft,tube):
        B[:n,:n]+=shear(x,x,geo)
        B[-1,:n]+=L*x**2/(2*E*I(*geo))
        B[-1,-1]+=L**3/(E*I(*geo))
    B[-1,-1]+=L**2*(rot+relief/E*(1/I(10.30,8)-1/I(*shaft)))
    B[:-1,-1]=B[-1,:-1]
    X=np.kron(np.vstack([np.c_[np.ones(n),x/L],[0,1]]),np.eye(2))
    J=np.zeros((m,m+6))
    J[:,:m]=np.eye(m)
    J[:,m:m+4]=X
    W=np.kron(np.linalg.inv(B),np.eye(2))
    assert np.linalg.eigvalsh(W).min()>0
    return x,B,J,W

def run(key,F,P0,n=48,g=.01,K=5e4,k=5e4,nr=6,nt=144,ng=24,scale=1.,play=0.,raw=None,relief=0.,rot=0.,extra=0.):
    a,b=(65.42,81.95) if key[0]=='L' else (65.95,81.42)
    L=b-a
    h=(L-relief)/n
    q,w=leggauss(ng)
    t=b-73-7*q
    f=7*w[:,None]*(F[1:3]/14+np.outer(84*q/14**3,[F[5],-F[4]]))
    M=t@f
    assert norm(M-((b-73)*F[1:3]-[F[5],-F[4]]))<1e-8
    x,B,J,W=kernel(b,L,n,relief,rot)
    m=2*n+2
    e=np.vstack([shear(x,t,tube)@f,L*t**2@f/(2*E*I(*tube))]).ravel()
    y,da=ring(nr,nt)
    ca=scale*L/E*(1/A(*shaft)+1/area)
    ca+=extra+relief/E*(1/A(10.30,8)-1/A(*shaft))
    zref=P0/(area*k) if k else 0.
    assert k or P0==0
    delta=2*zref+P0*ca-play
    # v = elastic increment, sleeve rigid translation, L*base tilt, two face approaches.
    base=np.zeros((m+6,m+6))
    base[:m,:m]=W
    base[-2:,-2:]=1/ca if k else np.eye(2)
    load=np.zeros(m+6)
    load[m:m+4]=np.r_[f.sum(0),M/L]
    if k:load[-2:]=delta/ca
    faces=[]
    for i,sgn in enumerate((1,-1)):
        idx=np.arange(m+2,m+4) if not i else np.arange(m-2,m)
        ids=np.r_[idx,m+4+i]
        T=np.c_[sgn*y/L,np.ones(len(y))]
        if i:
            ids=np.r_[ids,m+2,m+3]
            T=np.c_[T,T[:,:2]]
        faces.append((ids,T,T[:,:2]@e[-2:] if i else 0.))
    def state(v,full=False):
        d=(e+J@v).reshape(-1,2)
        r=norm(d[:-1],axis=1)
        a=np.maximum(0,r-g)
        zz=a/np.maximum(r,1e-30)
        u=base@v
        obj=.5*v@u-load@v+.5*K*h*(a@a)
        rad=K*h*zz[:,None]*d[:-1]
        if full:
            grad=u-load+J[:-2].T@rad.ravel()
            H=base.copy()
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
        for ids,T,offset in faces:
            comp=T@v[ids]+offset
            p=k*comp.clip(min=0)
            obj+=.5*(da*p)@comp
            if full:
                pressures.append(p)
                grad[ids]+=T.T@(da*p)
                H[np.ix_(ids,ids)]+=T.T@((k*da*(comp>0))[:,None]*T)
        if full:return obj,grad,H,d,rad,np.array(pressures)
        return obj
    v=np.zeros(m+6)
    v[-2:]=zref-play/2
    for it in range(100):
        obj,grad,H,d,rad,p=state(v,True)
        if abs(grad).max()<1e-7:break
        # regularize rigid modes while a contact patch is being found.
        reg=1e-5 if abs(grad).max()<.01 else 100.
        step=solve(H+np.eye(len(v))*reg,-grad)
        alpha=1.
        while state(v+alpha*step)>obj+1e-4*alpha*(grad@step)+1e-11:
            alpha*=.5
            assert alpha>1e-13
        v+=alpha*step
    else:raise RuntimeError((key,P0,n,g,K,k,play,abs(grad).max()))
    th=np.vstack([v[m+2:m+4],d[-1]])/L
    # Axial translation is a free mode on full separation. Choose equal
    # residual clearances at the two outer edges, avoiding Gauss undersampling.
    free=delta+R*sum(norm(th,axis=1))
    if k and free<=0 and p.max()<1.e-6:
        v[-2:]=free/2-R*norm(th,axis=1)
        obj,grad,H,d,rad,p=state(v,True)
    P=p@da
    C=(p*da)@y*np.array([[1],[-1]])
    Fbal=norm(rad.sum(0)-f.sum(0))
    Mbal=norm(x@rad+C.sum(0)-M)
    Pbal=max(abs(P-(delta-v[-2:].sum())/ca)) if k else 0.
    kin=abs(v[:m].reshape(-1,2)+B@np.vstack([rad,C[1]/L])).max()
    assert max(Fbal,Pbal,Mbal)<1e-5 and kin<1e-9,(Fbal,Pbal,Mbal,kin)
    # Point loads give piecewise-linear moments, so include all the breakpoints.
    u=np.unique(np.r_[0,x,t,L-relief,L])
    ma=np.maximum(x-u[:,None],0)@rad+C[1]
    ms=np.maximum(t-u[:,None],0)@f-ma
    out=dict(P0=P0,n=n,g=g,K=K,k=k,nr=nr,nt=nt,ng=ng,scale=scale,play=play,L=L,b=b,ca=ca,delta=delta,
             Fy=f[:,0].sum(),Fz=f[:,1].sum(),My=M[0],Mz=M[1],M=norm(M),dy=v[m],dz=v[m+1],
             radMy=x@rad[:,0],radMz=x@rad[:,1],line=norm(rad,axis=1).max()/h,active=sum(norm(rad,axis=1)>1e-6),
             Fbal=Fbal,Mbal=Mbal,Pbal=Pbal,kin=kin,grad=abs(grad).max(),it=it)
    for i,label in enumerate(('root','cap')):
        ecp=(-1)**i*C[i]/P[i] if P[i]>1e-9 else np.zeros(2)
        assert norm(ecp)<=R and P[i]>=0
        z=v[-2+i]
        out.update({label+'_'+j:l for j,l in dict(P=P[i],Cy=C[i,0],Cz=C[i,1],C=norm(C[i]),ey=ecp[0],ez=ecp[1],ecc=norm(ecp),
               ty=th[i,0],tz=th[i,1],tilt_mrad=1000*norm(th[i]),z=z,areaFrac=(da@(p[i]>0))/area,
               pMax=k*max(z+R*norm(th[i]),0),pMin=k*max(z-R*norm(th[i]),0),open=max(R*norm(th[i])-z,0) if k else '').items()})
    for name,geo,bend,sign in [('shaft',shaft,ma,1),('tube',tube,ms,-1)]:
        stress=norm(bend,axis=1)*geo[0]/(2*I(*geo))
        out.update({name:stress.max(),name+'_pos':u[stress.argmax()],name+'_root':stress[0],
                    name+'_axial':sign*P[1]/A(*geo),name+'_abs':stress.max()+P[1]/A(*geo)})
    if relief:
        neck=norm(C[1])*5.15/I(10.30,8)
        out.update(relief=relief,extra=extra,rot=rot,neck=neck,neck_abs=neck+P[1]/A(10.30,8),
                   shaft_all=max(out['shaft'],neck),shaft_all_abs=max(out['shaft_abs'],neck+P[1]/A(10.30,8)))
    if raw is not None:
        for xx,dd,rr in zip(x,d,rad):
            raw['radial'].append(dict(P0=P0,x=xx,dy=dd[0],dz=dd[1],Ry=rr[0],Rz=rr[1]))
        for tt,ff in zip(t,f):
            raw['applied'].append(dict(P0=P0,t=tt,fy=ff[0],fz=ff[1]))
        for yy,aa,pp in zip(y,da,p.T):
            raw['faces'].append(dict(P0=P0,y=yy[0],z=yy[1],area=aa,root=pp[0],cap=pp[1]))
        for xx,m1,m2 in zip(u,ma,ms):
            raw['sections'].append(dict(P0=P0,u=xx,shaftY=m1[0],shaftZ=m1[1],tubeY=m2[0],tubeZ=m2[1]))
    return out

if __name__=='__main__':
    inputs=list(cases())
    raw={k:[] for k in ('applied','faces','radial','sections')}
    write("inputs",[dict(**c,**dict(zip(('Fx','Fy','Fz','Mx','My','Mz'),F))) for c,F in inputs])
    levels=(0,250,500,1000,2000,4000)
    rows=[]
    for c,F in inputs:
        check=c["key"]=="LC" and c["tag"]=="RS"
        for P0 in levels:
            r=run(c["key"],F,P0,raw=raw if check else None)
            rows.append(dict(**c,**r))
    write("baseline",rows)
    for key,arr in raw.items():write(key,arr)
    for r in rows:
        if r["tag"]=='RS' and r["key"]=='LC':
            print(*[round(r[x],5) for x in ("P0","cap_P","root_C","cap_C","line","shaft","tube","root_pMax","cap_pMax","root_open","cap_open")])
    prev=read(root/"M4LR12_20261217"/"rock.csv")
    tests=[]
    retract=[]
    for c,F in inputs:
        row,=[j for j in prev if j["tag"]==c["tag"] and j["key"]==c["key"] and int(j["n"])==48 and float(j["gap"])==.01 and float(j["K"])==5e4]
        r=run(c["key"],F,0,k=0)
        for P0 in levels:
            r2=run(c['key'],F,P0,play=.035)
            retract.append(dict(**c,**r2))
        diff=r['line']-float(row["line"])
        assert abs(diff)<1e-4
        tests.append(dict(**c,**r,deltaLine=diff,deltaTilt=r['root_tilt_mrad']-float(row['rigidTilt'])))
    write("free",tests)
    write("retract",retract)
    c,F=next((c,F) for c,F in inputs if c['key']=='LC' and c['tag']=='RS')
    tests2=[]
    for P0 in levels:
        for args in [dict(k=k) for k in [1e4,5e4,2e5]]+[dict(g=g) for g in (0,.005,.02)]+[dict(K=K) for K in (1e4,2e5)]+[dict(scale=s) for s in (2,5)]:
            tests2.append(run("LC",F,P0,**args))
    for play in (.005,.01,.02,.035,.045,.06):
        tests2.append(run("LC",F,0,play=play))
    write("sensitivity",tests2)
    grid=[]
    for P0 in (0,500,4000):
        for n,nr,nt,ng in [(24,3,72,24),(48,6,144,24),(48,12,288,24),(48,6,144,96),(96,12,288,96),(192,16,576,192)]:
            grid.append(run("LC",F,P0,n=n,nr=nr,nt=nt,ng=ng))
    write("mesh",grid)
    unloaded=run("LC",np.zeros(6),4000.)
    assert abs(unloaded["cap_P"]-4000.)<1e-8 and unloaded["cap_open"]==0 and unloaded["root_C"]<1e-8
    allrows=rows+tests+tests2+grid+retract
    for batch in (rows,tests,tests2,grid,retract,allrows):
        print(len(batch),*[str(key)+'='+str(max(abs(r[key]) for r in batch)) for key in ("Fbal","Mbal","Pbal","kin","grad","it")])

    opts=dict(relief=.16,extra=1.5/(E*A(10.30,8)))
    for name,rot in [('j13',0.),('j13_rot',1.5/(E*I(10.30,8)))]:
        jrows=[]
        jraw={k:[] for k in raw}
        for c,F in inputs:
            for P0 in levels:
                check=c['key']=='LC' and c['tag']=='RS' and P0==500
                r=run(c['key'],F,P0,rot=rot,raw=jraw if check else None,**opts)
                if check:print(name,r)
                jrows.append(dict(**c,**r))
        write(name,jrows)
        for key,arr in jraw.items():write(name+'_'+key,arr)
    retract=[]
    for c,F in inputs:
        for P0 in levels:
            r=run(c['key'],F,P0,play=.035,**opts)
            retract.append(dict(**c,**r))
    write("j13_retract",retract)
    c,F=next((c,F) for c,F in inputs if c['key']=='LC' and c['tag']=='RS')
    grid=[]
    for P0 in (0,500,4000):
        for n,nr,nt,ng in [(24,3,72,24),(48,6,144,24),(48,12,288,24),(48,6,144,96),(96,12,288,96),(192,16,576,192)]:
            grid.append(run("LC",F,P0,n=n,nr=nr,nt=nt,ng=ng,**opts))
    write("j13_mesh",grid)
