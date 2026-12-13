"""Exact column selection for frozen C-Z and one-shot normal-force correction."""
from dataclasses import dataclass
from math import fsum

import numpy as np

INDEPENDENT=np.array([2,3,4])   # Fz, Mx, My
TAUTOLOGICAL=np.array([0,1,5])  # Fx, Fy, Mz
FOOT_CELLS=720
FULL_COLS=4321


@dataclass(frozen=True)
class NormalCZ:
    columns: np.ndarray
    equality_rows: np.ndarray
    retained_ub: np.ndarray
    eliminated_ub: np.ndarray
    c: np.ndarray
    eq: np.ndarray
    rhs: np.ndarray
    ub: object
    ub_rhs: np.ndarray
    bounds: tuple
    diagnostics: dict

    def embed(self,y):
        z=np.asarray(y,dtype=float)
        if z.shape!=self.c.shape or not np.isfinite(z).all():
            raise ValueError("normal candidate needs one finite number per active material cell plus the original margin")
        x=np.zeros(FULL_COLS)
        x[self.columns]=z
        return x


def finite_problem(lp):
    m=lp["m"]
    if lp["kind"]!="Z" or len(m["sides"])!=2*FOOT_CELLS:
        raise ValueError("C-Z original two-foot grid is required")
    sides=np.asarray(m["sides"])
    if not np.array_equal(sides,np.repeat([0,1],FOOT_CELLS)):
        raise ValueError("archived physical grid must remain in L/R material order")
    area=np.asarray(m["area"])
    point=np.asarray(m["points"])
    if point.shape!=(2*FOOT_CELLS,3) or not np.isfinite(point).all() or not np.isfinite(area).all() or min(area)<0.:
        raise ValueError("invalid finite material grid")
    left=np.flatnonzero((sides==0)&(area>0.))
    if len(left)!=696 or not np.array_equal(np.flatnonzero(lp["active"]),left):
        raise ValueError("original active set must contain 696 left material cells")
    if np.ptp(point[left,2])!=0.:
        raise ValueError("nominal left grid is not exactly horizontal and coplanar")
    cols=np.r_[3*left+2,FULL_COLS-1]
    eq=np.asarray(lp["Aeq"],dtype=float)
    rhs=np.asarray(lp["b"],dtype=float)
    if eq.shape!=(6,FULL_COLS) or rhs.shape!=(6,) or lp["Aub"].shape[1]!=FULL_COLS:
        raise ValueError("signed original full matrix dimensions differ")
    if not (np.all(eq[TAUTOLOGICAL[:,None],cols]==0.) and np.all(rhs[TAUTOLOGICAL]==0.)):
        raise ValueError("Fx/Fy/Mz must be structural zeros of the normal problem")
    inactive=np.setdiff1d(np.arange(2*FOOT_CELLS),left)
    if any(tuple(lp["bounds"][3*i+k])!=(0.,0.) for i in inactive for k in range(3)):
        raise ValueError("right and cut material forces must remain strictly fixed to zero")
    bounds=tuple(tuple(lp["bounds"][j]) for j in cols)
    if not all(lo is not None and np.isfinite(lo) and lo>=0. for lo,_ in bounds):
        raise ValueError("nonnegative bounds required for row removal")
    if not np.all(np.asarray(lp["c"])[cols[:-1]]==0.) or float(lp["c"][cols[-1]])!=-1.:
        raise ValueError("original capacity-margin objective differs")
    H=eq[INDEPENDENT[:,None],cols]
    singular=np.linalg.svd(H[:,:-1]*np.array([1.,10.,10.])[:,None],compute_uv=False)
    if singular[-1]<=1e-4:
        raise ValueError("normal Fz/Mx/My rows do not have robust rank 3")
    reduced=lp["Aub"][:,cols].tocsr(copy=True)
    reduced.eliminate_zeros()
    rhs_ub=np.asarray(lp["bub"],dtype=float)
    positive=np.asarray((reduced>0).sum(axis=1)).ravel()
    # These rows have only nonpositive coefficients, nonnegative variables
    # and nonnegative RHS. Excluding them cannot remove any feasible y.
    redundant=(positive==0)&(rhs_ub>=0.)
    keep=np.flatnonzero(~redundant)
    drop=np.flatnonzero(redundant)
    return NormalCZ(cols,INDEPENDENT.copy(),keep,drop,np.asarray(lp["c"])[cols],H,rhs[INDEPENDENT],
                    reduced[keep],rhs_ub[keep],bounds,
                    dict(original_columns=FULL_COLS,reduced_columns=len(cols),
                         rank=3,singular_scaled=singular,pressure_cells=len(left),inactive_cells=len(inactive),
                         original_ub_rows=lp["Aub"].shape[0],retained_ub_rows=len(keep),
                         eliminated_ub_rows=len(drop),left_plane_z_m=point[left[0],2]))


def original_check(lp,x,original,*,pre=True):
    """Read every original row in original world/material order."""
    if x.shape!=(FULL_COLS,) or not np.isfinite(x).all():
        raise ValueError("full vector invalid")
    eq=lp["Aeq"]@x-lp["b"]
    if np.max(abs(eq[:3]))>1e-5 or np.max(abs(eq[3:]))>1e-6:
        raise ValueError("original six-dimensional pre-correction balance exceeds tolerance" if pre else
                         "original six-dimensional balance after correction exceeds tolerance")
    lo,hi=original
    slack=lp["Aub"]@x-lp["bub"]
    if np.max(slack,initial=0.)>1e-7:
        raise ValueError("original inequalities exceed tolerance")
    if np.max(np.r_[lo-x,x-hi],initial=0.)>1e-7:
        raise ValueError("original pressure or variable bounds exceed tolerance")
    fixed=(lo==0.)&(hi==0.)
    if np.any(x[fixed]!=0.):
        raise ValueError("original strictly zero cell changed")
    return eq


def correction_factory(module):
    """One predeclared 3x3 solve with robust inverse/roundoff enclosure."""
    def correct(lp,xx):
        m=lp["m"]
        f=np.asarray(xx[:-1]).copy()
        vec=f.reshape(-1,3)
        if np.any(vec[:,:2]!=0.) or np.any(vec[~lp["active"]]!=0.):
            raise ValueError("normal-only or original strict zero data changed")
        if not (np.all(lp["Aeq"][TAUTOLOGICAL]@xx==0.) and np.all(lp["b"][TAUTOLOGICAL]==0.)):
            raise ValueError("Fx/Fy/Mz cannot be corrected by three normal columns")
        cap=lp["pressure"]
        pressure_guard=cap-vec[:,2]
        eligible=np.flatnonzero(lp["active"] & (vec[:,2]>1e-6) & (pressure_guard>1e-6) & (module.BETA*vec[:,2]>1e-6))
        A=np.asarray(m["Aeq"])
        # Pick one basis once, in original physical-key order. No fallback basis.
        pick=[]
        for cell in eligible:
            cols=pick+[3*int(cell)+2]
            scaled=A[INDEPENDENT[:,None],cols]*np.array([1.,10.,10.])[:,None]
            if np.linalg.svd(scaled,compute_uv=False)[-1]>1e-4:
                pick=cols
            if len(pick)==3:
                break
        if len(pick)!=3:
            raise ValueError("no strict-interior rank-3 normal correction basis")
        X=A[INDEPENDENT[:,None],pick]
        inv=np.linalg.solve(X,np.eye(3))
        before=m["b"]-module.longdot(A,f)
        step=inv@before[INDEPENDENT]
        f[pick]+=step
        after=m["b"]-module.longdot(A,f)
        deltaA=2*module.POINT_ROUND_M
        float_eps=np.finfo(float).eps
        source=np.array([4e-13,9.81*module.MASS_FIRST_ROUND_KGM,9.81*module.MASS_FIRST_ROUND_KGM])
        rho=(abs(after[INDEPENDENT])+source+np.r_[0.,[deltaA*fsum(abs(f))]*2]+
             64*float_eps*(abs(A[INDEPENDENT])@abs(f)))
        arithmetic_defect=abs(np.eye(3)-inv@X)+32*float_eps*(abs(inv)@abs(X)+np.eye(3))
        coef_bound=np.broadcast_to(np.array([0.,deltaA,deltaA])[:,None],X.shape)
        Q=arithmetic_defect+abs(inv)@coef_bound
        eta=float(np.linalg.norm(Q,ord=np.inf))
        if eta>=1e-7:
            raise ValueError("independent normal basis inverse lacks error margin")
        g=abs(inv)@rho
        # Using an infinity norm for the inverse perturbation series while
        # retaining the first componentwise term keeps exact zero cells frozen.
        e=g+(eta/(1.-eta))*max(g)
        e+=32*float_eps*(abs(f[pick])+abs(step)+e)
        interval=np.zeros_like(f)
        interval[pick]=e
        if not np.isfinite(f).all() or np.any(f.reshape(-1,3)[:,:2]!=0.) or np.any(f.reshape(-1,3)[~lp["active"]]!=0.):
            raise ValueError("correction changed original strict zero or produced nonfinite force")
        return f,interval,dict(one_correction=True,dimension=3,
            independent_rows=["Fz","Mx","My"],structurally_zero_rows=["Fx","Fy","Mz"],
            columns=pick,basis_condition=float(np.linalg.cond(X)),
            perturbation_norm_infinity=eta,raw_residual_6=before,corrected_residual_6=after,
            deterministic_delta_N=step,source_and_roundoff_rhs_bound=rho,correction_component_bound_N=e)
    return correct


def embedded_contact(lp,problem,y,module,weight):
    """Production data interface: reconstruct full vector, certify, then recheck all original LP rows."""
    x=problem.embed(y)
    bounds=lp["bounds"]
    limits=(np.array([-np.inf if a is None else a for a,b in bounds]),
            np.array([np.inf if b is None else b for a,b in bounds]))
    original_check(lp,x,limits)
    val=module.certify_contacts(lp,x,weight,correction_fn=correction_factory(module))
    out=np.r_[val["foot_grid_force_N"].ravel(),x[-1]]
    e=np.r_[val["component_guard_N"].ravel(),0.]
    residual=original_check(lp,out,limits,pre=False)
    A=lp["Aub"]
    # Inherited signed row tolerance also applies to the solved (inset) matrix.
    # Original physical constraints get separate tighter checks in certify_contacts.
    row_guard=abs(A)@e+32*np.finfo(float).eps*(abs(A)@abs(out)+abs(lp["bub"]))
    u_max=float(np.max(A@out-lp["bub"]+row_guard,initial=0.))
    lim_guard=e+32*np.finfo(float).eps*abs(out)
    lim_guard[(limits[0]==0.)&(limits[1]==0.)]=0.
    b_max=float(np.max(np.r_[limits[0]-out+lim_guard,out-limits[1]+lim_guard],initial=0.))
    if max(u_max,b_max)>1e-7:
        val["issues"].append("conservative original solved bound or inequality exceeds the signed numerical tolerance")
        val["passed"]=False
    val.update(full_raw=x,full_corrected=out,raw_reduced=np.asarray(y),original_equilibrium_residual=residual,
               robust_original_LP_row_overrun=u_max,robust_original_LP_bound_overrun=b_max,
               objective=float(lp["c"]@out),original_contacts_capacity_and_pressure_checked=True,
               physical_friction_allowance_N=float(val["other_conservative_margins"]["friction_N"]))
    return val



def certify_candidate(lp,problem,y,module,weight,feet,helpers):
    """Future same-key production certifier. Does not dispatch or authorize a solver."""
    contacts=embedded_contact(lp,problem,y,module,weight)
    if not contacts["passed"]:
        return contacts
    return module.certify_ports(lp,contacts,weight,feet,helpers)