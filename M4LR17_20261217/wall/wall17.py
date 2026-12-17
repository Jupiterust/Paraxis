"""LC cap half-patches from the archived STEP. Units N, mm, MPa."""
from pathlib import Path
import csv, hashlib, sys, time
import gmsh, numpy as np
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
root=Path('E:/Paraxis/M4LR16_20261217')
step=root/'J16T_fitted.step'
assert hashlib.sha256(step.read_bytes()).hexdigest().upper()=='7588597D848E8478BB694BD521310CE77A03FC14DAB41A7FDAFE70D1FD2CB594'
assert hashlib.sha256((root/'zones.csv').read_bytes()).hexdigest().upper()=='42F7528A8DE4610CF4F7FF244B57F1167957722B2DBC9CBB881583D27DE45820'
with (root/'zones.csv').open(encoding='utf-8-sig') as f:
    zones=[q for q in csv.DictReader(f) if q['label']=='T' and q['zone']=='cap' and float(q['K'])==50000 and not float(q['tilt'])]
E=210000.;nu=.30; mu=E/(2+2*nu);lam=2*mu*nu/(1-2*nu)
c=3.45
M=gmsh.model; O=M.occ
def shape(tail,slot,w):
    gmsh.clear()
    allv=O.importShapes(str(step))
    v=[q for q in allv if abs(O.getMass(*q)-575.0372188626)<1e-3 and np.linalg.norm(np.array(O.getCenterOfMass(*q))-[-42.718828,-124.988755,-46.911912])<1e-3]
    assert len(v)==1 and len(allv)==36
    O.remove([q for q in allv if q!=v[0]],recursive=True)
    # LC axis from short12.axis. Flip local y and z, translate to t=a-s.
    a,b=.7393778472906672,.673290723934185
    R=Rotation.from_matrix([[0,1,0],[-a,0,b],[b,0,a]]).as_rotvec()
    O.translate(v,0,125,0)
    O.rotate(v,0,0,0,*R,np.linalg.norm(R))
    O.translate(v,0,0,65.42)
    assert np.linalg.norm(np.array(O.getCenterOfMass(*v[0]))-[.01124461646,0,2.0])<1
    def box(*args):return [(3,O.addBox(*args))]
    def capsule(x,length,r):
        h=.2
        q=box(x,-h,c-r,length,2*h,2*r)
        for y in (-h,h):
            q=O.fuse(q,[(3,O.addCylinder(x,y,c,length,0,0,r))])[0]
        return q
    if slot:
        if tail:v=O.fuse(v,capsule(7.25,.72,1.26))[0]
        v=O.cut(v,capsule(-12,24,.84))[0]
        if tail:v=O.cut(v,capsule(7.50,.9,.95))[0]
    v=O.intersect(v,box(3 if tail else -9,0,1.5,6,w,4))[0]
    O.synchronize()
    assert len(v)==1 and len(M.getEntities(3))==1
    return O.getMass(*v[0])

def mesh(h):
    M.mesh.clear()
    gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary',0)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints',0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature',0)
    gmsh.option.setNumber('Mesh.MeshSizeMax',h*2.6)
    gmsh.option.setNumber('Mesh.MeshSizeMin',.7*h)
    f=M.mesh.field.add('MathEval')
    M.mesh.field.setString(f,'F',f'{h} + 0.26*Max(0, Sqrt(y*y+(z-3.45)^2)-1.15)')
    M.mesh.field.setAsBackgroundMesh(f)
    M.mesh.generate(3)
    nt,xx,_=M.mesh.getNodes()
    ids=np.full(int(nt.max())+1,-1,dtype=np.int32)
    ids[nt]=np.arange(len(nt))
    t=ids[M.mesh.getElementsByType(4)[1].reshape(-1,4)]
    tri=ids[M.mesh.getElementsByType(2)[1].reshape(-1,3)]
    X=xx.reshape(-1,3)
    assert t.min()==0 and len(np.unique(t))==len(X)
    return X,t,tri

def rho(X,d):
    return np.hypot(np.maximum(X[...,1]-d,0),X[...,2]-c)

def bearing(X,tri,d,r,sign,mode,tail):
    ok=(abs(rho(X[tri],d)-r)<1e-6).all(1)
    if d:ok&=(X[tri,1]<=d+1e-6).all(1)
    faces=tri[ok]
    p=X[faces]
    area=.5*np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)
    # symmetric 3-point rule
    L=(np.ones((3,3))+3*np.eye(3))/6
    x,y,z=(L@p).transpose(2,0,1)
    a=np.maximum(y-d,0);b=z-c
    norm=np.hypot(a,b)
    n=np.stack([np.zeros_like(a),a/norm,b/norm],axis=2)
    pressure=np.maximum(0,sign*n[:,:,2])
    if d:pressure*=np.cos(np.pi*y/(2*d))
    if mode=='matched':pressure=np.where(sign*b>0,np.cos(np.pi*np.clip(y,0,.2)/.4),0.)
    if mode=='narrow':pressure=pressure**6
    if mode=='bias':
        pts=np.array([(float(q['x']),float(q['f'])/float(q['width']))for q in zones if (float(q['x'])>0)==bool(tail)])
        pressure*=np.interp(x,*pts.T)
    f=L.T@((pressure*area[:,None]/3)[:,:,None]*n)
    scale=50/abs(f[:,:,2].sum())
    F=np.zeros_like(X)
    np.add.at(F,faces,f*scale)
    return F,pressure.max()*scale,area.sum()

def elast(X,t):
    q=X[t];A=np.concatenate([np.ones(q.shape[:2]+(1,)),q],axis=2)
    V=np.linalg.det(A)/6
    assert V.min()>0
    G=np.linalg.inv(A)[:,1:,:].transpose(0,2,1)
    # C_ijkl = lambda delta_ij delta_kl + mu (delta_ik delta_jl + delta_il delta_jk)
    H=G[:,:,:,None,None]*G[:,None,None,:,:]
    K=lam*H+mu*H.transpose(0,1,4,3,2)+mu*(G@G.transpose(0,2,1))[:,:,None,:,None]*np.eye(3)[None,None,:,None,:]
    dof=(3*t[:,:,None]+np.arange(3,dtype=np.int32)).reshape(-1,12)
    i,j=np.broadcast_arrays(dof[:,:,None],dof[:,None,:])
    mat=coo_matrix(((K.reshape(-1,12,12)*V[:,None,None]).ravel(),(i.ravel(),j.ravel())),shape=(X.size,X.size)).tocsc()
    return G,V,mat

def solve(tail,slot,w,h,cad,modes=('base','bias','narrow')):
    X,t,tri=mesh(h)
    print('start',tail,slot,w,h,len(t),flush=True)
    d=.2*slot;r=.82+.02*slot
    G,V,K=elast(X,t)
    assert abs(V.sum()/cad-1)<.01
    fix=np.zeros(X.shape,dtype=bool)
    fix[X[:,2]<1.500001]=True
    fix[X[:,1]<1e-6,1]=True
    free=~fix.ravel()
    lu=splu(K[free][:,free],permc_spec='MMD_AT_PLUS_A')
    centroid=X[t].mean(1)
    x,y,z=centroid.T
    near=rho(centroid,d)<1.15
    front=(y<.40)&(z>2.35)&(z<c-r)
    back=(y<.4)&(z>c+r)
    def rms(mask):return np.sqrt(np.average(vm[mask]**2,weights=V[mask]))
    rows=[]
    for sign in [-1,1]:
        for mode in modes:
            F,pmax,area=bearing(X,tri,d,r,sign,mode,tail)
            U=np.zeros_like(X)
            U[~fix]=lu.solve(F[~fix])
            res=(K@U.ravel()).reshape(X.shape)-F
            R=res*fix
            balance=np.linalg.norm((R+F).sum(0))
            moment=np.linalg.norm(np.cross(X,R+F).sum(0))
            grad=U[t].transpose(0,2,1)@G
            eps=.5*(grad+grad.transpose(0,2,1))
            sig=2*mu*eps+lam*np.trace(eps,axis1=1,axis2=2)[:,None,None]*np.eye(3)
            dev=sig-np.trace(sig,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
            vm=np.sqrt(1.5*(dev**2).sum((1,2)))
            work=(F*U).sum()
            energyErr=abs(work-(V*(eps*sig).sum((1,2))).sum())
            residual=np.max(abs(res[~fix]))
            assert max(balance,moment,residual)<1e-6 and energyErr<1e-9 and abs(F[:,2].sum()-sign*50)<1e-8
            peak=centroid[np.argmax(vm*near)]
            rows.append(dict(tail=tail,slot=slot,w=w,h=h,n=len(X),ntet=len(t),cad=cad,meshV=V.sum(),area=area,sign=sign,mode=mode,pmax=pmax,wallMax=vm[near].max(),wallRMS=rms(near),webRMS=rms(front),rearRMS=rms(back),globalMax=vm.max(),peakX=peak[0],peakY=peak[1],peakT=peak[2],xForce=F[:,2]@X[:,0]/(50*sign),workHalf=work,compliance_um100=1000*work/50,forceErr=balance,momentErr=moment,energyErr=energyErr,residual=residual))
            if w==3 and h==.095 and mode in ['base','bias'] and (sign==-1 or mode=='base'):
                np.savez_compressed(f'raw_{tail}_{slot}_{sign}_{mode}',X=X,t=t,V=V,F=F,U=U,R=R,fix=fix,vm=vm,E=E,nu=nu)
    print('done',*[round(row['wallMax'],1) for row in rows],flush=True)
    return rows

if __name__=='__main__':
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal',0)
    gmsh.option.setNumber('General.NumThreads',1)
    resume='--resume-round' in sys.argv
    with open('wall17.csv','a' if resume else 'w',encoding='utf-8-sig',newline='')as out:
        writer=None
        for w in [3,4.5]:
            for slot in [0,1]:
                for tail in [0,1]:
                    if resume and not slot and w==3:continue
                    cad=shape(tail,slot,w)
                    for h in ([.21,.14,.095]+([.075] if not slot and not tail else []) if w==3 else [.14]):
                        rows=solve(tail,slot,w,h,cad)
                        if writer is None:
                            writer=csv.DictWriter(out,fieldnames=rows[0])
                            if not resume:writer.writeheader()
                        writer.writerows(rows)
                        out.flush()
    gmsh.finalize()


