"""M4-L15. Adapted from L14 coupled.calc, hub.joint14.kernel. N, mm, MPa."""
from coupled import flank
from hub.joint14 import *

def flex(x,t,geo,modulus):
    a=np.minimum.outer(x,t)
    b=np.maximum.outer(x,t)
    return a*a*(3*b-a)/(6*modulus*I(*geo))+a/(.9*modulus/2.6*A(*geo))

@lru_cache(None)
def beam(L,count,Et,stick):
    x=(np.arange(count)+.5)*(L-.16)/count
    if stick:x=np.r_[x,L] # zero radial weight, unknown face shear
    n=len(x);m=2*n+2
    B=np.zeros((n+1,n+1))
    for geo,modulus in [(shaft,E),(tube,Et)]:
        B[:-1,:-1]+=flex(x,x,geo,modulus)
        B[-1,:-1]+=L*x*x/(2*modulus*I(*geo))
        B[-1,-1]+=L**3/(modulus*I(*geo))
    B[-1,-1]+=L**2*(rot14+.16/E*(1/I(*tip)-1/I(*shaft)))
    if stick:
        # Last 0.16 mm of shaft sees end shear as well as end moment
        db=(1/I(*tip)-1/I(*shaft))/E
        ds=(1/A(*tip)-1/A(*shaft))*2.6/(.9*E)
        B[-2,-2]+=.16**3*db/3+.16*ds
        B[-1,-2]+=L*.16**2*db/2
    B[:-1,-1]=B[-1,:-1]
    X=np.kron(np.vstack([np.c_[np.ones(n),x/L],[0,1]]),np.eye(2))
    J=np.zeros((m,m+6))
    J[:,:m]=np.eye(m)
    J[:,m:m+4]=X
    W=np.kron(np.linalg.inv(B),np.eye(2))
    assert np.linalg.eigvalsh(W).min()>0
    return x,B,J,W

def calc(key,F,P0,Et,settle=0.,N=3,n=48,nr=6,nt=144,record=None,stick=False,ng=24):
    kt=50000.
    a,b=(65.42,81.95) if key[0]=='L' else (65.95,81.42)
    L=b-a;h=(L-.16)/n;K=50000.;g=.01;k=50000.
    q,w=leggauss(ng)
    t=b-73-7*q
    f=7*w[:,None]*(F[1:3]/14+np.outer(84*q/14**3,[F[5],-F[4]]))
    M=t@f
    x,B,J0,W=beam(L,n,Et,stick)
    count=n;n=len(x)
    wh=np.full(n,K*h);wh[count:]=0
    J=np.pad(J0,((0,0),(0,3)))
    m=2*n+2
    e=np.vstack([flex(x,t,tube,Et)@f,L*t**2@f/(2*Et*I(*tube))]).ravel()
    y,da=ring(nr,nt);Y,dA=flank(nr,nt,N)
    ca=L/(area*Et)+((L-.16)/A(*shaft)+1.66/A(*tip))/E
    C=ca+2/(k*area)+1/(kt*dA.sum())
    delta=P0*C-settle
    base=np.zeros((m+9,m+9));base[:m,:m]=W;base[-3:,-3:]=1/ca
    load=np.zeros(m+9);load[m:m+4]=np.r_[f.sum(0),M/L];load[-3:]=delta/ca
    V=np.r_[m+4,m+5]
    faces=[
     (np.r_[m+2,m+3,m+6],np.c_[y/L,np.ones(len(y))],0.,da,k),
     (np.r_[m-2,m-1,m+2,m+3,V,m+7],np.c_[-y/L,-y/L,-y/L,np.ones(len(y))],-y@e[-2:]/L,da,k),
     (np.r_[V,m+8],np.c_[Y/L,np.ones(len(Y))],0.,dA,kt)]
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
    v=np.zeros(m+9)
    v[-3:]=np.array([1/(area*k),1/(area*k),1/(kt*dA.sum())])*max(delta/C,1)
    # Lock root and cap transverse offsets via d_root=d_L=0, eliminating 4 rigid modes.
    if stick:
        T=np.delete(np.eye(len(v)),np.s_[m:m+4],axis=1)
        T[m+2:m+4]=-T[m-4:m-2]
        v[m+2:m+4]=-e[m-4:m-2]
    for it in range(100):
        obj,grad,H,d,rad,p=state(v,True)
        if stick:grad=T.T@grad;H=T.T@H@T
        if abs(grad).max()<1e-7:break
        reg=1e-5 if abs(grad).max()<.01 else 100.
        step=solve(H+np.eye(len(grad))*reg,-grad)
        descent=grad@step
        if stick:step=T@step
        alpha=1.
        while state(v+alpha*step)>obj+1e-4*alpha*descent+1e-11:
            alpha*=.5
            assert alpha>1e-13
        v+=alpha*step
    else:raise RuntimeError((key,P0,it,grad.max()))
    chi=v[V]/L;phi=norm(chi)
    theta=np.array([v[m+2:m+4]/L,d[-1]/L+chi])
    p0,pc,pt=p
    P=(delta-v[-3:].sum())/ca
    moments=[(p0*da)@y,-(pc*da)@y,-(pt*dA)@Y,np.zeros(2)]
    cr,cc,ct,cp=moments
    rr=np.zeros(2);rc=np.zeros(2)
    if stick:
        rc=(M-x@rad-cr-cc)/L
        rr=f.sum(0)-rad.sum(0)-rc
        rad[-1]=rc
    checks=np.r_[P-np.array([p0@da,pc@da,pt@dA]),rad.sum(0)+rr-f.sum(0),x@rad+cr+cc-M,cc-ct]
    chk=np.max(abs(checks));assert chk<2e-6
    kin=abs(v[:m].reshape(-1,2)+B@np.vstack([rad,cc/L])).max()
    assert kin<1e-9
    r0=v[m:m+2];r1=r0+v[m+2:m+4]+flex([L],t,tube,Et)[0]@f
    for geo,modulus in [(shaft,E),(tube,Et)]:
        r1=r1-flex([L],x,geo,modulus)[0]@rad-L**2*cc/(2*modulus*I(*geo))
    r1-=.16**2*(.16*rc/3+cc/2)*(1/I(*tip)-1/I(*shaft))/E+.16*rc*(1/A(*tip)-1/A(*shaft))*2.6/(.9*E)
    if stick:assert norm(r1)<1e-9
    u=np.unique(np.r_[0,x,t,L-.16,L])
    ma=np.maximum(x-u[:,None],0)@rad+cc
    ms=np.maximum(t-u[:,None],0)@f-ma
    assert norm(ms[0]-cr)<2e-6 and norm(ms[-1]+cc)<1e-7
    bend=norm(ms,axis=1)*7/I(*tube)
    shear_force=(t>u[:,None])@f-(x>u[:,None])@rad
    faceOpen=np.maximum(0.,7*norm(theta,axis=1)-v[-3:-1])
    if record is not None:
        np.savez_compressed(record,x=x,rad=rad,displ=d[:-1],t=t,f=f,y=y,da=da,Y=Y,dA=dA,p0=p0,pc=pc,pt=pt,chi=chi,theta=theta,z=v[-3:],moments=moments,
                            Et=Et,L=L,ca=ca,C=C,P=P,P0=P0,N=N,v=v,B=B,u=u,ma=ma,ms=ms,delta=delta,settle=settle,r0=r0,r1=r1,e=e,F=F,rr=rr,rc=rc)
    return dict(stick=int(stick),Et=Et,P0=P0,settle=settle,N=N,n=count,nr=nr,nt=nt,ng=ng,L=L,ca=ca,delta=delta,C=C,retained=max(0.,delta/C),P=P,
        root=norm(cr),cap=norm(cc),thread=norm(ct),phi=phi*1000,
        zThr=v[-1],pThr=kt*max(0,v[-1]+phi*5.5),frac=(dA@(pt>0))/dA.sum(),
        rootOpen=faceOpen[0],capOpen=faceOpen[1],pRoot=k*max(0,v[-3]+7*norm(theta[0])),
        pCap=k*max(0,v[-2]+7*norm(theta[1])),line=norm(rad[:count],axis=1).max()/h,
        neck=P/A(*tip)+norm(cc)*5.15/I(*tip),res=chk,kin=kin,grad=abs(grad).max(),it=it,
        tube_axial=P/area,tube_bend=max(bend),tube_pos=u[bend.argmax()],tube_abs=max(bend)+P/area,
        tube_shear_avg=norm(shear_force,axis=1).max()/area,
        rootSlip_um=norm(r0)*1000,capSlip_um=norm(r1)*1000,rootR=norm(rr),capR=norm(rc),
        muMin=max(norm(rr),norm(rc))/P,preShort_um=P0*L/(area*Et)*1e3,preEnergy_mJ=P0**2*L/(2*area*Et))

def ident(r):
    return (r['tag'],r['key'],int(r['ix']),float(r['flip']),int(r['P0']),round(float(r['settle'])*1000),int(r['N']))

def main():
    from itertools import product
    src=root/'M4LR14_20261217'
    old={ident(row):row for name in ('coupled','trade','settled') for row in read(src/(name+'.csv'))
         if float(row['gap'])==.005 and float(row['extraC'])==0 and int(row['P0']) in (2000,2500,3000)}
    items=list(cases())
    assert len(items)==24
    s=[];out=[];audit=[];grid=[]
    for stick,mod,N,P0,um in product([False,True],[210,110,75],[3,2],[2000,2500,3000],[0,2,5]):
        rows=[]
        for c,F in items:
            focus=c['tag']=='RS' and c['key']=='LC' and P0==2500 and um==5
            record=('trace_' + ('stick_' if stick else '')+f'RS_LC_{mod}_{N}') if focus else None
            args=(c['key'],F,P0,mod*1000,um*.001,N)
            r={**c,**calc(*args,record=record,stick=stick)}
            rows.append(r)
            if not stick and mod==210 and ident(r) in old:
                row=old[ident(r)]
                assert float(row['Q'])==0
                diff={k:r[k]-float(row[k]) for k in 'delta C retained P root cap thread phi zThr pThr frac rootOpen capOpen pRoot pCap line neck'.split()}
                assert max(map(abs,diff.values()))<1e-5
                audit.append({**c,'P0':P0,'um':um,'N':N,**diff})
            if focus and N==3:
                grid.append(r)
                for n,nr,nt,ng in [(96,12,288,96),(192,16,576,192)]:
                    grid.append({**c,**calc(*args,n=n,nr=nr,nt=nt,ng=ng,stick=stick)})
        out.extend(rows)
        s.append(dict(stick=int(stick),E_GPa=mod,N=N,P0=P0,um=um,low=min(r['retained'] for r in rows),high=max(r['retained'] for r in rows),
          rootLift=sum(r['rootOpen']>1e-9 for r in rows),capLift=sum(r['capOpen']>1e-9 for r in rows),
          overMu02=sum(r['muMin']>.2 for r in rows),
          **{j:max(r[j] for r in rows) for j in 'rootOpen capOpen tube_abs tube_shear_avg pRoot pCap pThr neck line phi rootSlip_um capSlip_um rootR capR muMin preShort_um preEnergy_mJ res kin grad'.split()}))
    assert len(audit)==len(old)==360
    write('summary',s);write('elastic',out[:1296]);write('stick',out[1296:]);write('audit',audit);write('grid',grid)
    vols=[float(r['V']) for r in read(src/'J14C_fitted.csv') if r['id'].endswith('_sleeve')]
    assert len(vols)==4
    write('density',[dict(rho_g_cm3=d,volume_mm3=sum(vols),mass_g=sum(vols)*d*.001,delta_g=sum(vols)*(d-7.85)*.001) for d in (7.85,4.50,2.70)])
    print(len(out),len(grid),len(audit))
if __name__=='__main__':main()
