"""Interval automatic derivatives of the original K012 Q1 formula.

Only the primitive state values at Q1 appear in the dual evaluations.
No shifted state, finite-difference sample, or call to a physics solver.
"""
from control import *
from mpmath import iv
from math import nextafter,inf

iv.dps=55
CAP=[2,2,.010,.002,.002,.050]
def v(x,e=0):return iv.mpf(x)+iv.mpf([-e,e])
def bounds(a):return [nextafter(float(a.a),-inf),nextafter(float(a.b),inf)]
def mid(a):return (float(a.a)+float(a.b))/2
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def length(a):return iv.sqrt(dot(a,a))
def ab(a):return max(abs(float(a.a)),abs(float(a.b)))
class Jet:
    def __init__(self,x,d=0):
        self.x=v(x);self.d=v(d)
    @staticmethod
    def other(y):return y if isinstance(y,Jet) else Jet(y)
    def __add__(self,y):
        y=self.other(y);return Jet(self.x+y.x,self.d+y.d)
    __radd__=__add__
    def __neg__(self):return Jet(-self.x,-self.d)
    def __sub__(self,y):return self+-self.other(y)
    def __rsub__(self,y):return self.other(y)+-self
    def __mul__(self,y):
        y=self.other(y);return Jet(self.x*y.x,self.d*y.x+self.x*y.d)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=self.other(y);assert float(y.x.a)*float(y.x.b)>0
        return Jet(self.x/y.x,(self.d*y.x-self.x*y.d)/(y.x*y.x))
    def __rtruediv__(self,y):return self.other(y)/self
    def sqrt(self):
        e=iv.sqrt(self.x);return Jet(e,self.d/(2*e))
    def sin(self):return Jet(iv.sin(self.x),iv.cos(self.x)*self.d)
    def cos(self):return Jet(iv.cos(self.x),-iv.sin(self.x)*self.d)

def root(j,i,name):return [iv.mpf(r) for r in j['root_bounds'][i][name]]
def make_state(s):
    q,j,geom=s['q'],s['j'],s['geom']
    Oc=root(j,0,'O');Or=root(j,1,'O')
    E,C,W=[root(j,0,p) for p in ('E','C','W')]
    track=[(r-l)/2 for r,l in zip(Or,Oc)]
    T=-(E[2]-C[2])/(E[0]-C[0])
    gamma=iv.atan2(T,v(1))
    chi=v(q['headings'][0],j['proof']['endpoint_chi_source_error_bound']+j['proof']['chi_Taylor_tail_rad']+2e-12)
    rel=[v(ang)*iv.pi/180+v(0,2e-9) for ang in s['rec']['body_log_deg']]
    w=v(geom['w'],1e-9)
    CE=v(geom['CE'],1e-9)
    OC=v(geom['OC'],1e-9)
    # Left W height is constant per the two main-rim active inequalities.
    # Use its fixed model radius, not the stored near-zero gap.
    r=v(j['end_wheels'][0]['radius'],1e-9)
    return dict(K=track,Oz=Oc[2],gamma=gamma,chi=chi,r=r,CE=CE,OC=OC,w=w,log=rel,archived_W=W)

def invlog(x,axis):
    # Bernoulli series (theta < .002 on Q1 source interval); coefficient
    # tail after term |theta|^4/30240 and its directional derivative are
    # separately enclosed. Terms are for the spatial (left) Jacobian.
    jet=isinstance(x[0],Jet)
    theta2=dot(x,x)
    rem=Jet(v(0,1e-18),v(0,1e-18)) if jet else v(0,1e-18)
    vec=[Jet(a) for a in axis] if jet else axis
    c=theta2*theta2/30240+theta2/720+1/12+rem
    X=cross(x,vec)
    XX=cross(x,X)
    return [a-.5*b+q*c for a,b,q in zip(vec,X,XX)]

def fields(q,u,mode):
    K=q['K'];sz=q['Oz'];gamma=q['gamma'];chi=q['chi']
    w=q['w'];CE=q['CE'];oc=q['OC'];wr=q['r']
    vrot=u[3:]
    jet=isinstance(gamma,Jet)
    C=chi.cos() if jet else iv.cos(chi)
    S=chi.sin() if jet else iv.sin(chi)
    tg=gamma.sin()/gamma.cos() if jet else iv.sin(gamma)/iv.cos(gamma)
    T=tg*C
    norm=(1+T*T).sqrt() if jet else iv.sqrt(1+T*T)
    ce_x=CE/norm;ce_z=-ce_x*T
    zc=wr-sz-w*ce_z
    xr=oc*oc-zc*zc
    xc=-xr.sqrt() if jet else -iv.sqrt(xr)
    arm=xc+w*ce_x
    rotate=cross(vrot,K)
    vo=[u[0]/1000-rotate[0],-2*rotate[1],u[1]/1000-rotate[2]]
    chi_d=(vo[0]*S-vo[1]*C)/arm
    # Specialization of the left CPE chart: z(E)=r+(1-w)CE_z.
    T_d=(1+tg*tg)*C*u[2]-tg*S*chi_d
    ce_z_d=-CE*T_d/(norm*norm*norm)
    drop=-1000*(1-w)*ce_z_d
    omega=[x for x in vrot] if not jet else [x.x for x in vrot]
    k=invlog(q['log'],omega)[2]*(180/iv.pi) if not jet else invlog(q['log'],omega)[2]*Jet(180/iv.pi)
    return dict(a=drop,k=k,chi_d=chi_d,arm=arm,OC_horizontal=xc,vO=vo,cex=ce_x,cez=ce_z)

def checked_input(s):
    w=s['w'];q=s['q'];fn=w['attaining_free_coords']
    from fractions import Fraction
    free=[v(1)]+[v(float(Fraction(f)),2e-16) for f in fn]
    U=[dot([iv.mpf(x) for x in row],free) for row in w['exact_input_affine_intervals']]
    # p, z, omega_X/Y are free numerical inputs in the exact elimination.
    for i in (0,1,3,4):
        U[i]=v(w['nominal_witness_u'][i],2e-16)
    return U

def derive(s):
    p=make_state(s)
    ui=checked_input(s)
    base=fields(p,ui,'base')
    assert float(base['a'].a)>.9999 and float(base['arm'].a)>.13 and float(base['OC_horizontal'].b)<-.19
    Y=[]
    deriv=[]
    for j,c in enumerate(CAP):
        u=[v(c if k==j else 0) for k in range(6)]
        x=fields(p,u,'state_rate')
        rot=cross(u[3:],p['K'])
        jl=invlog(p['log'],u[3:])
        z=dict(K=[Jet(x,y) for x,y in zip(p['K'],rot)],
               Oz=Jet(p['Oz'],x['vO'][2]),gamma=Jet(p['gamma'],u[2]),chi=Jet(p['chi'],x['chi_d']),
               log=[Jet(x,y) for x,y in zip(p['log'],jl)],
               **{k:Jet(p[k]) for k in ('r','CE','OC','w')})
        f=fields(z,[Jet(u) for u in ui],'dual')
        b=f['k']/f['a']
        Y.append(b.d)
        deriv.append(dict(column=j,state_phi_rate=bounds(x['chi_d']),d_a=bounds(f['a'].d),d_k=bounds(f['k'].d),g=bounds(b.d)))
    # Orthogonal projection onto the true equal-height kernel.
    arow=[iv.mpf(r) for r in s['q']['metric_coeff_enclosure']['a']]
    l=[a*c for a,c in zip(arow,CAP)]
    n=dot(l,l);assert float(n.a)>0
    proj=[g-r*dot(l,Y)/n for g,r in zip(Y,l)]
    order=sorted(range(6),key=lambda j:ab(proj[j]),reverse=True)
    j=order[0]
    Q=abs(proj[j])
    assert float(Q.a)>max(float(abs(proj[k]).b) for k in order[1:])>0
    w=[-x/Q for x in proj]
    w[j]=v(-1 if mid(proj[j])>0 else 1)
    vworld=[x*c for x,c in zip(w,CAP)]
    d=fields(p,vworld,'prefix_rate')
    assert float(dot(Y,w).b)<0
    return dict(state=p,u=ui,base=base,cols=deriv,g=Y,l=l,n=n,proj=proj,w=w,v=vworld,
                cost_delta=dot(Y,w),pivot_index=j,prefix=d)
