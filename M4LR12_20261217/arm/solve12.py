from condense12 import *
def solve(C,G,t,c0,delta):
    # Primal-dual active set with gap continuation
    active=np.ones(len(C),bool)
    steps=0
    alpha=0.
    h=1.
    while True:
        c=c0+alpha*delta
        trial=active.copy()
        ok=False
        for it in range(30):
            ix=np.flatnonzero(trial)
            d=G[ix]
            if len(ix)<8 or np.linalg.matrix_rank(d)<8:break
            y=la.solve(C[np.ix_(ix,ix)],np.c_[d,c[ix]],assume_a='pos',check_finite=False)
            q=np.linalg.solve(d.T@y[:,:8],t+d.T@y[:,8])
            steps+=1
            f=np.zeros(len(C))
            f[ix]=y[:,:8]@q-y[:,8]
            gap=C@f+c-G@q
            nex=f-gap/np.diag(C)>-1e-9
            if np.array_equal(nex,trial):
                ok=True
                active=trial
                break
            trial=nex
        if not ok:
            assert alpha>0 and h>1e-7,(alpha,h,t)
            h/=2
            alpha=old+h
        elif alpha==1 or np.all(delta==0):break
        else:
            old=alpha
            h=min(1.-alpha,2*h)
            alpha+=h
    assert min(f)>-1e-7 and min(gap)>-1e-9 and abs(f*gap).max()<1e-7 and abs(G.T@f-t).max()<1e-6
    return f,gap,q,steps
def fit(d,a,u):
    return np.linalg.solve(d.T@(a[:,None]*d),d.T@(a*u))
def metrics(f,a,p):
    return dict(peak=max(f/a),xpeak=p[(f/a).argmax(),0],eff=f.sum()**2/(f@(f/a)),edge=f[abs(p[:,0])>5].sum()/sum(f),total=f.sum())
def run(nt,cols,cases):
    src=np.load('C%d.npz'%nt)
    B,S,Pi,Ni,Ai,Di=[src[k] for k in ('B','S','Pi','Ni','Ai','Di')]
    m=len(Ai)
    G=la.block_diag(Di,D)
    rows=[]
    data=[]
    for idx in cols:
        w=W[idx]
        t=w[[1,2,4,5]]
        u0=M@w[[0,3]]
        for ci,eb,sf,co in cases:
            C=B*(15000./eb)
            C[:m,:m]+=sf*S[:m,:m]
            C[m:,m:]+=H
            c0=np.r_[-sf*S[:m,m:]@t,u0]
            delta=np.r_[np.full(m,ci),np.full(len(A),co)]
            f,gap,q,it=solve(C,G,np.tile(t,2),c0,delta)
            fi,fo=f[:m],f[m:]
            arm=H@fo+u0
            shaft=sf*(S[:m,m:]@t-S[:m,:m]@fi)+Di@(q[:4]+q[4:])
            sleeve=B@f*(15000./eb)
            bi=sleeve[:m]+Di@q[4:]
            bo=-sleeve[m:]+D@q[4:]
            err=max(abs(np.r_[bi-shaft,arm-bo]+delta-gap))
            assert err<1e-9
            qa=fit(D,Ao,arm)
            qs=fit(Di,Ai,shaft)
            qb=fit(Di,Ai,bi)
            def tilt(q):return np.linalg.norm(q[2:])*1000
            row={k:meta[idx][k] for k in ['tag','load','ix','mirror','motor','scene']}
            row.update(i=len(rows),i11=idx*7+2,ci=ci,eb=eb,shaftFactor=sf,co=co,it=it,angle=tilt(qs-qa),innerAngle=tilt(qs-qb),bow=max(abs(shaft-Di@qs)),balance=max(abs(G.T@f-np.tile(t,2))),fmin=min(f),gmin=min(gap),comp=max(abs(gap*f)),recon=err)
            for label,fj,aj,pj in [('in',fi,Ai,Pi),('out',fo,Ao,P)]:
                row.update({label+'_'+k:v for k,v in metrics(fj,aj,pj).items()})
            data.append([w,fi,fo,gap,q,arm,bi,bo,shaft])
            rows.append(row)
            if idx==3:log(nt,len(rows)-1,*[round(row[k],5) for k in ('ci','eb','shaftFactor','co','in_peak','out_peak','angle','in_edge','out_edge','in_eff','out_eff')])
    save('contact%d'%nt,rows)
    np.savez_compressed('map%d.npz'%nt,**{k:np.array(x) for k,x in zip(('w','fi','fo','gap','q','arm','bi','bo','shaft'),zip(*data))})
    for k in ('balance','comp','recon','in_peak','out_peak','angle'):
        log(nt,k,max((r[k],r['i']) for r in rows))
if __name__=='__main__':
    cases=[(x,15000,1,0) for x in [0,.01,.02,.04]]+[(.02,15000,0,0),(.02,7500,1,0),(.02,30000,1,0),(.02,15000,1,.01)]
    run(32,range(15),cases)
    run(24,range(15),[cases[2]])
