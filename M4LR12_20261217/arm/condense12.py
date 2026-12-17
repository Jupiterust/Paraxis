"""Local linear-elastic contact. Units N, mm, rad. Run from arm/."""
from pathlib import Path
import csv, time, hashlib
import numpy as np
import scipy.sparse as sp
import scipy.linalg as la
import skfem as sk
from skfem.models.elasticity import linear_elasticity,lame_parameters
from scipy.sparse.linalg import splu
prev=Path('E:/Paraxis/M4LR11_20261217/arm')
def read(path):
    with open(path,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
base=np.load(prev/'normal.npz')
H,M,A,D,P,n=[base[k] for k in ('H','M','A','D','P','n')]
Ao=A*9/7
W=np.load(prev/'map.npz')['w'][::7]
meta=read(prev/'contact.csv')[::7]
assert len(W)==len(meta)==15
clock=time.monotonic()
def log(*args):print(round(time.monotonic()-clock,2),*args,flush=True)
# rigid field [u,omega] -> u+omega x r
def rigid(p):
    b=np.zeros((len(p),3,6))
    b[:,:,:3]=np.eye(3)
    x,y,z=p.T
    b[:,0,4],b[:,0,5]=z,-y
    b[:,1,3],b[:,1,5]=-z,x
    b[:,2,3],b[:,2,4]=y,-x
    return b.reshape(-1,6)
def ring(nt,nx,nr,shaft=False):
    dr,dt,dx=np.indices((nr+1,nt,nx+1)).reshape(3,-1)
    index=np.arange(len(dr)).reshape(nr+1,nt,nx+1)
    r=np.linspace(4,7,nr+1)[dr] if shaft else np.linspace(7.02,9,nr+1)[dr]
    da=2*np.pi/nt
    xyz=np.c_[14*dx/nx-7,r*np.cos(dt*da),r*np.sin(dt*da)]
    i,j,k=np.indices((nr,nt,nx)).reshape(3,-1)
    cells=np.array([index[i+u,(j+v)%nt,k+w] for u,v,w in sk.MeshHex().p.T.astype(int)])
    m=sk.MeshHex(xyz.T.copy(),cells)
    b=sk.Basis(m,sk.ElementVector(sk.ElementHex1()),intorder=2)
    assert np.array_equal(b.nodal_dofs.T.ravel(),np.arange(b.N))
    E,nu=(210000.,.30) if shaft else (15000.,.33)
    K=sk.asm(linear_elasticity(*lame_parameters(E,nu)),b).tocsc()
    volume=np.sum(b.dx)
    assert abs(volume/(np.ptp(r**2)*14*nt*np.sin(da)/2)-1)<1.e-10
    R=rigid(xyz)
    assert abs(K@R).max()<1.e-6
    # Pin a numerical gauge only. Both RHS and output are projected off rigid modes.
    idx=index[0,0,0],index[0,0,-1],index[0,nt//2,0]
    fix=np.r_[3*idx[0]+np.arange(3),3*idx[1]+np.array([1,2]),3*idx[2]+2]
    free=np.setdiff1d(np.arange(b.N),fix)
    L=splu(K[free,:][:,free],permc_spec='MMD_AT_PLUS_A')
    log('factor',nt,nx,nr,shaft,b.N,volume)
    # Inner interface uses a common angular and axial grid on the two solids.
    ids=index[-1 if shaft else 0].ravel()
    Ni=xyz[ids].copy()
    Ni[:,0]=0
    Ni/=np.linalg.norm(Ni,axis=1)[:,None]
    Pi=7*Ni
    Pi[:,0]=xyz[ids,0]
    Ai=np.full(len(ids),7*da*14/nx)
    Ai[abs(Pi[:,0])==7]*=.5
    assert abs(sum(Ai)-196*np.pi)<1e-9
    Di=np.c_[Ni[:,1:],np.cross(Pi,Ni)[:,1:]]
    Ti=sp.coo_matrix((Ni.ravel(),(np.repeat(np.arange(len(ids)),3),(3*ids[:,None]+np.arange(3)).ravel())),shape=(len(ids),b.N)).tocsr()
    if shaft:
        # Section resultant at the proximal end. Lump the areas of annular bands.
        end=np.flatnonzero(dx==0)
        a=3./nr
        weights=np.minimum(r[end]+a/2,7)**2-np.maximum(r[end]-a/2,4)**2
        g=np.repeat(weights,3)
        Re=rigid(xyz[end])
        Tload=np.zeros((b.N,4))
        Tload[(3*end[:,None]+np.arange(3)).ravel()]=(g[:,None]*Re)@np.linalg.solve(Re.T@(g[:,None]*Re),np.eye(6)[:,[1,2,4,5]])
        T=sp.vstack([Ti,sp.csr_matrix(Tload.T)]).tocsr()
        expected=np.vstack([Di,np.eye(4)])
    else:
        # Ray intersects polygon sides, keeping interpolated normal moment about x zero.
        ang=np.arctan2(n[:,2],n[:,1])% (2*np.pi)
        j=np.floor(ang/da).astype(int)
        coef=np.sin(ang-j*da)
        coef/=coef+np.sin((j+1)*da-ang)
        loc=np.clip((P[:,0]+7)*nx/14,0,nx)
        k=np.minimum(loc.astype(int),nx-1)
        z=loc-k
        To=sp.csr_matrix((len(P),b.N))
        for v,w in [(0,1-coef),(1,coef)]:
            for u,s in [(0,1-z),(1,z)]:
                dest=index[-1,(j+v)%nt,k+u]
                To+=sp.coo_matrix(((n*(w*s)[:,None]).ravel(),(np.repeat(np.arange(len(P)),3),(3*dest[:,None]+np.arange(3)).ravel())),shape=To.shape)
        T=sp.vstack([Ti,-To]).tocsr()
        expected=np.vstack([Di,-D])
    err=np.max(abs(T@R-np.c_[np.zeros(len(expected)),expected[:,:2],np.zeros(len(expected)),expected[:,2:]]))
    assert err<1e-10
    Q=np.linalg.qr(R,mode='reduced')[0]
    TQ=T@Q
    C=np.empty((T.shape[0],T.shape[0]))
    residual=0.
    for i in range(0,len(C),24):
        s=slice(i,i+24)
        f=T[s].T.toarray()-Q@TQ[s].T
        u=np.zeros_like(f)
        u[free]=L.solve(f[free])
        u-=Q@(Q.T@u)
        residual=max(residual,abs(K@u-f).max())
        C[:,s]=T@u
    sym=abs(C-C.T).max()
    log('rigid map,elastic,symmetry',err,residual,sym)
    assert residual<1.e-7 and sym<1e-11
    return (C+C.T)/2,Pi,Ni,Ai,Di
if __name__=='__main__':
    for nt,nx,nr in [(32,12,2),(24,8,2)]:
        B,Pi,Ni,Ai,Di=ring(nt,nx,nr)
        S,*_=ring(nt,nx,nr,True)
        np.savez('C%d.npz'%nt,B=B,S=S,Pi=Pi,Ni=Ni,Ai=Ai,Di=Di)
        log('saved',nt)
