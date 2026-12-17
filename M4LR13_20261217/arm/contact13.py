"""Contact sensitivity. Reuse verified L12 normal influence matrices, C2 R5."""
import sys
from pathlib import Path
old=Path("E:/Paraxis/M4LR12_20261217/arm")
sys.path.insert(0,str(old))
from solve12 import solve,fit,metrics,W,meta,H,M,Ao,D,P,n,prev,read,save,log,rigid,la,np
import hashlib

def inputs():
    rows=[]
    for base, names in [(prev,['normal.npz','map.npz','mesh.npz','contact.csv']),
        (old,['solve12.py','condense12.py','stress.csv']+[f'{name}{nt}.npz' for name in ['C','map'] for nt in [24,32,40]])]:
        manifest=(base.parent/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()
        for name in names:
            p=base/name
            digest=hashlib.sha256(p.read_bytes()).hexdigest().upper()
            assert digest+'  arm/'+name in manifest
            rows.append(dict(file=p.as_posix(),sha256=digest))
    save('inputs',rows)

def profile(p,L):
    return np.maximum(0,1-(7-np.abs(p[:,0]))/L)**2

def calc(nt,cases,cols):
    src=np.load(old/f'C{nt}.npz')
    B,S,Pi,Ni,Ai,Di=[src[k] for k in ('B','S','Pi','Ni','Ai','Di')]
    m=len(Ai)
    C=B.copy()
    C[:m,:m]+=S[:m,:m]
    C[m:,m:]+=H
    G=la.block_diag(Di,D)
    rows=[]
    data=[]
    baseline=np.load(old/f'map{nt}.npz')
    ref={k:baseline[k] for k in ('fi','fo','q','w')}
    for idx in cols:
        w=W[idx]
        t=w[[1,2,4,5]]
        u0=M@w[[0,3]]
        c0=np.r_[-S[:m,m:]@t,u0]
        for ci,co,L,a,b in cases(idx):
            delta=np.r_[ci+b*profile(Pi,L),co+a*profile(P,L)]/1000
            f,gap,q,it=solve(C,G,np.tile(t,2),c0,delta)
            fi,fo=f[:m],f[m:]
            arm=H@fo+u0
            shaft=S[:m,m:]@t-S[:m,:m]@fi+Di@(q[:4]+q[4:])
            sleeve=B@f
            bi=sleeve[:m]+Di@q[4:]
            bo=-sleeve[m:]+D@q[4:]
            assert max(abs(np.r_[bi-shaft,arm-bo]+delta-gap))<1e-9
            qa=fit(D,Ao,arm)
            qs=fit(Di,Ai,shaft)
            row={k:meta[idx][k] for k in ['tag','load','ix','mirror','motor','scene']}
            row.update(grid=nt,i=len(rows),idx=idx,ci=ci,co=co,L=L,a=a,b=b,it=it,angle=np.linalg.norm((qs-qa)[2:])*1000)
            for label,fj,aj,pj in [('in',fi,Ai,Pi),('out',fo,Ao,P)]:
                vals=metrics(fj,aj,pj)
                dist=7-np.abs(pj[:,0])
                rim=dist<1e-6
                vals.update(rimFrac=fj[rim].sum()/fj.sum(),rimPeak=max(fj[rim]/aj[rim]),depth=fj@dist/fj.sum())
                row.update({label+'_'+k:v for k,v in vals.items()})
            row['replay']=''
            if (ci,co,a,b)==(20,0,0,0):
                j=idx if nt!=32 else idx*8+2
                row['replay']=max(np.max(abs(ref[k][j]-x)) for k,x in zip(ref,[fi,fo,q,w]))
                assert row['replay']<1e-8
            data.append([w,fi,fo,gap,q,delta,arm,bi,bo,shaft])
            rows.append(row)
            if idx==3:log(nt,ci,co,L,a,b,*[round(row[k],4) for k in ('in_peak','out_peak','out_xpeak','angle','out_rimFrac','out_eff')])
    np.savez_compressed(f'raw{nt}.npz',**{k:np.array(x) for k,x in zip(('w','fi','fo','gap','q','delta','arm','bi','bo','shaft'),zip(*data))})
    save(f'contact{nt}',rows)
    log('done',nt,len(rows))


def trial(idx):
    cases=[(20,0,3,a,b)for a,b in [(0,0),(10,0),(0,10),(10,10),(20,0)]]
    cases.extend([(10,0,3,a,b)for a,b in [(0,0),(10,10)]])
    if idx in (3,12):
        cases.extend([(20,0,L,a,b)for L in (2,4)for a,b in [(10,0),(10,10)]])
        cases.extend([(ci,co,3,a,b)for ci,co in [(40,0),(20,10)]for a,b in [(0,0),(10,10)]])
        cases.extend([(20,0,3,a,b)for a,b in [(5,0),(5,10),(10,20)]])
    return cases
if __name__=='__main__':
    inputs()
    for nt in [24,32,40]:calc(nt,trial,range(len(W)))
