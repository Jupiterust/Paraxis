import numpy as np
a=np.asarray
def mx(x):return float(np.max(abs(x),initial=0.))
def S(v):
    x,y,z=v
    return a([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def lift(x):
    x=a(x)
    return np.pad(x,[(0,0)]*(x.ndim-1)+[(0,1)])
def build(j,rows,g,ind=False):
    ref=a(j['geom'][1]['world']['A']) if isinstance(j['geom'][1]['world'],dict) else None
    VA=lift(j['geom'][1]['P']['A']);om=lift(j['geom'][1]['omega'])
    n=np.array([0.,0.,1.]);ha=a(g['a_h']);ra=a(g['a_r']);H=a(g['S_mm'])/1000;R=a(g['C_mm'])/1000
    def V(p):
        w=np.zeros((3,25))
        if ind:
            for i in range(25):
                w[:,i]=VA[:,i]+np.cross(om[:,i],p-ref)
        else:w=VA-S(p-ref)@om
        w[:,23]+=np.cross(ha,p-H);w[:,24]+=np.cross(ra,p-R)
        return w
    if ind:
        # Assemble via the center screw and the exact affine derivative.
        p=a(g['mid_mm'])/1000;delta=a(g['e'])*.01
        om2=om.copy();om2[:,23]+=ha;om2[:,24]+=ra
        shift=np.column_stack([np.cross(om2[:,i],delta) for i in range(25)])
        mid=V(p)
        end=a([mid-shift,mid+shift])
    else:end=a([V(p/1000) for p in a(g['ends_mm'])])
    e=np.vstack((lift(rows['eq'][:14]),end.reshape(6,25)))
    return dict(E=e,end=end,old=a([V(p/1000) for p in a(g['old_ends_mm'])]),
        U=lift(rows['ports']),H=lift(rows['hub']),obs=lift(rows['obs']),task=lift(rows['task']),
        rim=lift(rows['rim']),omega=om,VA=VA,Aref=ref,W=a(j['geom'][1]['world']['W']),V=V,
        scale=np.r_[j['scale'],1.])
def sv_kernel(rows,scale,op):
    not_air=[i for i in range(len(scale)) if i!=21]
    m=a(rows)[:,not_air]*a(scale)[not_air]
    row=np.linalg.norm(m,axis=1);row=np.where(row>1e-14,row,1.)
    with op():
        _,s,v=np.linalg.svd(m/row[:,None],full_matrices=True)
    rank=int(sum(s>1e-10));k=np.zeros((len(scale),len(not_air)-rank));k[not_air]=a(scale)[not_air,None]*v[rank:].T
    return k,rank,s,row
