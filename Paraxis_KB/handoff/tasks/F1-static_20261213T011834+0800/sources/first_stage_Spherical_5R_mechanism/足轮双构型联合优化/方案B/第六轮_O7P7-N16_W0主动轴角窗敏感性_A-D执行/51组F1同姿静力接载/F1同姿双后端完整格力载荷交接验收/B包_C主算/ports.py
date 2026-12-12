"""Frozen ankle wrench map. Columns = constant and six world wrench coefficients.
All coefficient arithmetic uses directed interval operations on archived data.
No geometric root, fit or corrective solve."""
import math, mpmath
from mpmath import iv
iv.dps=55
I=iv.mpf
def limits(x):
    # Conversion to binary64 is widened even when the number is representable.
    return [math.nextafter(float(x.a),-math.inf),math.nextafter(float(x.b),math.inf)]
def vec(x): return [I(float(t)) for t in x]
def add(*vs): return [sum(c,I(0)) for c in zip(*vs,strict=True)]
def mul(k,v):return [k*x for x in v]
def neg(v):return mul(-1,v)
def sub(a,b):return add(a,neg(b))
def dot(a,b):return sum((x*y for x,y in zip(a,b,strict=True)),I(0))
def tr(a):return list(zip(*a,strict=True))
def cross(a,b):return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]
def mv(a,x):return [dot(row,x) for row in a]
def norm(x):return iv.sqrt(sum((i**2 for i in x),I(0)))
def vmax(v):return max(max(abs(x) for x in limits(t)) for t in v)
def maps(f,i,raw):
    g=f['g']; R=tr([vec(t) for t in f['R']]); z=mul(-I(9.81),[v[2] for v in R])
    # R is transposed here. q is the archived physical pitch input.
    ang=-I(f['q'][0]); co=iv.cos(ang); si=iv.sin(ang)
    r=[co,I(0),-si]; shift=mul(I(.014),[si,I(0),co]); sig=1-2*i
    O=list(map(vec,g['o'])); F=vec(g['F']); axes=list(map(vec,g['physical_outward']))
    # Cover discrepancies between kinematic and force-path coordinates.
    def points(k,name):
        return [[I([min(a,b),max(a,b)])+I(['-2e-12','2e-12']) for a,b in zip(v,w)]
                for v,w in zip(f['k'][k],raw[name])]
    U=points('c_m','U');V=points('p_m','V')
    d=[sub(v,u) for v,u in zip(V,U)]
    n=[mul(1/norm(v),v) for v in d]
    T=[[-cross(v,l)[1],-sig*dot(r,cross(sub(v,shift),l))] for v,l in zip(V,n)]
    (a,b),(c,h)=T
    det=a*h-b*c
    crank=[dot(cross(vec(ax),sub(u,o)),l) for ax,u,o,l in zip(g['a'],U,O,n)]
    if any(0 in x for x in [det,*crank]):raise ArithmeticError('branch indeterminate')
    inv=[ [h/det,-c/det],[-b/det,a/det] ]
    parts=f['new_parts']; S=[p for p in parts if p['host'] in ['I','S']]
    rods=[p for p in parts if p['host']=='长杆']; cr=[p for p in parts if p['host']=='曲柄']
    fixed=[p for p in parts if p['name'].split('_',1)[1] in ['驱动1','驱动2','支承桥','夹具']]
    other=[p for p in parts if p['host']=='CPE' and p not in fixed]
    assert len(fixed)==4 and len(rods)==len(cr)==2
    def column(k):
        w=[I(int(m==k)) for m in range(7)]
        Fw=mv(R,w[1:4]); Mw=mv(R,w[4:]); zero=vec([0,0,0])
        def weight(p):return mul(w[0]*I(p['m']),z)
        def grav(ps,point):
            return add(zero,*[weight(p) for p in ps])+add(zero,*[cross(sub(vec(p['local']),point),weight(p)) for p in ps])
        def qg(D,p):return mv(tr(list(map(vec,D))),weight(p))
        Q=add([-Mw[1],-sig*dot(r,sub(Mw,cross(shift,Fw)))],
              *[qg(p['D'],p) for p in S],*[mul(I(.5),qg(D,p)) for D,p in zip(f['D_V'],rods)])
        load=neg(mv(inv,Q)); vforces=[]; os=[]; tau=[]
        out={'rod_pressure_N':load}; res={}
        for j in range(2):
            vecn=mul(load[j],n[j]); mg=weight(rods[j]); half=mul(I(.5),mg)
            onU=sub(half,vecn);onV=add(half,vecn);vforces.append(onV)
            out['rod_force_on_rod_U'+str(j)]=neg(onU);out['rod_force_on_rod_V'+str(j)]=neg(onV)
            res['rod_force'+str(j)]=sub(mg,add(half,half)) # +/- load*n cancel
            res['rod_moment'+str(j)]=mul(-load[j]/norm(d[j]),cross(d[j],d[j]))
            arm=sub(U[j],O[j]); cw=weight(cr[j])
            force=add(onU,cw); mom=cross(arm,add(onU,mul(I(.5),cw)))
            os.append(force+add(mom,cross(sub(O[j],F),force)))
            out['O_on_support'+str(j)]=force+mom
            ax=axes[j]; axial=dot(ax,force)
            far=mul(1/I('.018'),add(cross(ax,mom),mul(I('.012'),sub(force,mul(axial,ax)))))
            near=neg(add(force,far)); hold=mul(-dot(ax,mom),ax)
            tau.append(dot(ax,hold))
            t='support_'+str(j)+'_'
            out.update({t+'near':near,t+'far':far,t+'axial_N':[axial],t+'output_holding_Nm':hold,
                        t+'near_radial':add(near,mul(axial,ax))})
            res[t+'force']=mul(I(0),force) # near := -force-far
            # Substitute far, near, hold. Triple product leaves (1-ax.ax)*mom.
            res[t+'moment']=mul(1-dot(ax,ax),mom)
        out['tau']=tau
        wf=add(*os,grav(fixed,F));out['F_on_CPE']=wf
        we=add(add(Fw,*vforces)+add(Mw,*[cross(v,t) for v,t in zip(V,vforces)]),grav(S,zero))
        out['E_on_CPE']=we
        roll=sub(we,grav([p for p in S if p['host']=='I'],zero))
        roll=roll[:3]+sub(roll[3:],cross(shift,roll[:3]));out['roll_S_on_I']=roll
        out['yaw_on_CPE_Nm']=[dot(mv(R,vec(f['yaw_axis_world'])),we[3:])]
        res['passive_Roll']=[dot(r,roll[3:])];res['passive_Pitch']=[we[4]]
        closure=sub(add(we,wf,zero+cross(F,wf[:3]),grav(other,zero)),add(Fw+Mw,grav(parts,zero)))
        # Cancel contact and common part terms exactly before bounding.
        # Each pair contributes midpoint gravity, and (V-U) x n = 0.
        mismatch=zero
        for j in range(2):
            for mid,part in [(mul(I(.5),add(U[j],V[j])),rods[j]),(mul(I(.5),add(U[j],O[j])),cr[j])]:
                mismatch=add(mismatch,cross(sub(mid,vec(part['local'])),weight(part)))
        res['assembly_force']=zero
        res['assembly_moment']=sub(mismatch,add(res['rod_moment0'],res['rod_moment1']))
        for orig,reduced in zip(closure,zero+res['assembly_moment']):
            assert 0 in (orig-reduced)
        return {**out,**{'res_'+k:v for k,v in res.items()}}
    cols=[column(k) for k in range(7)]
    data={key:tr([c0[key] for c0 in cols]) for key in cols[0]}
    meta=dict(T_m=[[limits(y) for y in row] for row in T],det_m2=limits(det),
              crank_m=list(map(limits,crank)),inverse_transpose_per_m=[[limits(y) for y in row] for row in inv],
              sigma_min_lower_m=limits(abs(det)/norm([a,b,c,h]))[0],
              coefficients_1_Fxyz_Mxyz={k:[[limits(x) for x in row] for row in group] for k,group in data.items()})
    return data,meta

def evaluate(m,w,axis):
    W=[I(1)]+[I(pair) for pair in w]
    values={k:mv(g,W) for k,g in m.items()}
    values['res_axis']=[y-I(pair) for y,pair in zip(values['tau'],axis)]
    residual={}
    for k,v in list(values.items()):
        if k.startswith('res_'):
            tol=1e-5 if k.startswith('res_rod_force') or (k.startswith('res_support') and k.endswith('force')) else 1e-6
            residual[k]=[vmax(v),tol]
        if k.endswith('near_radial'): values[k+'_N']=[norm(v)]
    return {k:[limits(x) for x in v] for k,v in values.items()},residual

