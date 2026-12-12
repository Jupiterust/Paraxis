"""Full grid and physical-wheel allocation for the named rigid contact modes."""
from co_space import *
from co_a import reserve
from scipy.spatial import ConvexHull
EPS=1.e-7
ERR_F=1.e-5
ERR_M=1.e-6
def load_problem(ctx,st,mode,feet=(False,False),release_zero=False):
    flags=[True,True,True,True]
    if mode=="3" or release_zero:flags[1]=False
    chars=tuple(("E" if feet[i] else "")+("W" if flags[i*2] else "")+("A" if flags[2*i+1] else "") for i in range(2))
    win=M.foot_geometry(st,ctx[-1],False)
    if any(o["k"]["stop"] for o in win):return None
    p=M.prepare(st,ctx,win,chars,
         weak=None)
    if p is None:return None
    # Remove Stage I 450 mode-only minimum wheel-load rows. Keep the
    # original foot friction, moment, CoP and drive row scaling.
    U=p["ub"].tocsr();u=p["u"]
    if chars==("WA","WA"):
        U=sparse.vstack((U[:-28],U[-24:]));u=np.r_[u[:-28],u[-24:]]
    bounds=list(p["bounds"])
    flags=np.asarray(flags)
    per=np.zeros((4,len(p["obj"])))
    for k,(side,role,b,point,_) in enumerate(p["system"]["points"]):
        if role:
            q=side*2+role-1
            if abs(point[2])>EPS or not flags[q]:
                bounds[3*k:3*k+3]=[(0.,0.)]*3
            else:
                bounds[3*k:3*k+3]=[(0.,0.),(0.,0.),(0.,TOTAL)]
            per[q,3*k+2]=1.
    return dict(p=p,active=np.flatnonzero(flags),R=per,U=U,u=u,box=bounds,
                A=p["eq"],b=p["b"],force=p["system"]["force"][:,0,2],feet=feet)
def ctrl_bounds(data,x):
    return max(mx(data["A"]@x-data["b"]),float(np.max(data["U"]@x-data["u"],initial=0.)))
def loadtest(ctx,st,mode,bucket,key,kind="wheels",method="highs-ipm",points=None,wheel_floor=None,reuse=None):
    feet=(kind=="positive",False)
    data=load_problem(ctx,st,mode,feet)
    if data is None:return dict(key=key,pass_=False,why="没有达标的闭链和接触变量")
    p=data["p"]
    n=len(p["obj"])
    # With feet force-free the wheel-only balance consumes exactly its
    # minimum mode. For positive foot pickup, the wheel lower bounds are
    # supplied separately by the zero-load witness and never taken from 450.
    A,b,U,rhs,box=data["A"],data["b"],data["U"],data["u"],data["box"]
    w=data["R"][data["active"]]
    if kind=="wheels":
        U=sparse.vstack((sparse.hstack((U,sparse.csr_matrix((U.shape[0],1)))),sparse.csr_matrix(np.c_[-w,np.ones(len(w))])))
        rhs=np.r_[rhs,np.zeros(len(w))]
        A=np.c_[A,np.zeros(len(A))]
        box=box+[(0.,TOTAL)]
        c=np.r_[np.zeros(n),-1.]
    elif kind=="positive":
        U=sparse.vstack((U,-sparse.csr_matrix(w)))
        rhs=np.r_[rhs,-np.broadcast_to(wheel_floor,(len(w),))]
        c=-data["force"][0].copy()
    else:
        raise ValueError(kind)
    prob=dict(c=c,A=A,b=b,U=U,u=rhs,box=box)
    if reuse is None:
        sol,idx=lp(bucket,key,prob,method,initial=dict(mode=mode,mode_wheel_forces="确切零切向，承载轮各自法向",
                     phase=kind,state=z.body_pose(st),wheel_floor=wheel_floor))
    else:
        idx=reuse["call"]
        arr=np.load(OUT/"原始解"/f"{idx:03}.npz")["x"]
        sol=scipy.optimize.OptimizeResult(x=arr,status=reuse["status"],message=reuse["message"],success=reuse["status"]==0)
 
    spec=dict(key=key,call=idx,status=int(sol.status),message=str(sol.message),mode=mode,kind=kind,pass_=False)
    if sol.success:
        x=sol.x[:n]
        met=edge.verify_solution(ctx,p,x)
        # Stage II contact routine is for foot-only models; it treats -1 as a Python index.
        grid=np.asarray(met["metrics"]["slot_contact_force"])
        met["full_contact"]=z.a2.contact_checks(dict(cell=np.arange(1440)),np.r_[grid.ravel(),0.])
        forces=[float(row["resultant_N"][2]) for row in met["all_wheels"]]
        # In the separated planar tire model local projection and translation
        # errors affect the equilibrium coefficients. Use a conditioning-based
        # force-box bound, with independent replay residual stated separately.
        wr=np.array([np.asarray(v["forces_N"])[:,2]@v["force_points_m"]/v["resultant_N"][2]
                     for i,v in enumerate(met["all_wheels"]) if i in data["active"] and v["resultant_N"][2]>0.])
        support=np.r_[np.ones((1,len(wr))),wr[:,:2].T/.10]
        sig=np.linalg.svd(support,compute_uv=False)[-1]
        cond_bound=(ERR_F+2*ERR_M/.10+4*TOTAL*EPS/.10)*np.sqrt(3)/sig if sig>1e-12 else None
        normal=float(np.sum(met["full_contact"]["grid"][:720,2]))
        lo=[forces[i]-cond_bound for i in data["active"]] if cond_bound is not None else []
        zero_grid=np.asarray(met["full_contact"]["grid"])
        exact=mx(zero_grid)==0. if kind=="wheels" else mx(zero_grid[720:])==0.
        exact_release=np.asarray(met["all_wheels"][1]["resultant_N"])
        if mode=="3":exact=exact and mx(exact_release)==0.
        passed=bool(met["pass_"] and exact and lo and min(lo)>0 and (kind!="positive" or normal-cond_bound>0.))
        met["precision"]=dict(force_moment_residual=met["metrics"]["floating"],fixture_contact_point_bound_m=EPS,
                              left_foot_normal_N=normal,wheel_normal_N=forces,wheel_normal_lower_N=lo,
                              force_error_guard_N=cond_bound,condition_singular=sig,
                              bound_scope="冻结刚性垂向扳手，缩放轮平衡矩阵的最小奇异值传播。轮力按显式两端/零切向见证，实物产差未界定。",
                              geometry_limit_m=EPS,twist_independent_Nm=met["independent_joint_error"])
        spec.update(pass_=passed,normal=normal,wheel_N=forces,guard_N=cond_bound,
                    h=met["metrics"]["foot_gaps_m"],shaft_tau=[w["axis_torque_Nm"] for w in met["all_wheels"]],
                    margins=met["joint_margin"],witness=met)
    save("同帧/"+key+".json",spec)
    return {k:v for k,v in spec.items() if k!="witness"}

def analytic_support(ctx,st,mode):
    fc=M.foot_geometry(st,ctx[-1],False)
    if any(a["k"]["stop"] for a in fc):return None
    mass=M.mass_book(st,ctx,fc)[1]
    w=z.all_wheels(st,ctx[1][0])
    retained=[v for v in w if mode=="4" or v["wheel"]!="WA-L"]
    center=np.vstack([v["contact_xyz_m"] for v in retained])
    hull=ConvexHull(center[:,:2])
    dist=-np.max(hull.equations[:,:2]@mass["CG_m"][:2]+hull.equations[:,2])
    return dict(CG_m=mass["CG_m"],margin_m=dist,outline=center[hull.vertices,:2],
                all_wheel_gaps_m=[v["contact_gap_m"] for v in w])
