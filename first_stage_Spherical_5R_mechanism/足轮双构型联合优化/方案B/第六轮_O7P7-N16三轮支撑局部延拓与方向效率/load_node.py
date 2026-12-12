"""Stage C and D solver ledger and independent same-frame readback."""
from nodes import *

def problem(st,fc,z,ctx):
    from scipy import sparse
    m=z.m
    # Frozen local-CPE branch has zero remote-law reaction. This substitutes
    # only the unused archived remote reference, as in the signed Q replay.
    before=m.hp.n.m.foot.reference
    def unused(chart,law):
        assert law is None
        return np.zeros(2),np.zeros((2,4))
    try:
        m.hp.n.m.foot.reference=unused
        p=m.prepare(st,ctx,fc,("W","WA"))
    finally:
        m.hp.n.m.foot.reference=before
    U=p["ub"];u=p["u"];A=p["eq"];b=p["b"];n=len(p["obj"])
    box=list(p["bounds"]); per=np.zeros((4,n))
    for k,(side,role,band,point,_) in enumerate(p["system"]["points"]):
        who=side*2+role-1
        assert who in KEEP and role in (1,2) and abs(point[2])<1e-7
        box[3*k:3*k+3]=[(0.,0.),(0.,0.),(0.,z.TOTAL)]
        per[who,3*k+2]=1.
    U=sparse.vstack([sparse.hstack([U,sparse.csr_matrix((U.shape[0],1))]),sparse.csr_matrix(np.c_[-per[list(KEEP)],np.ones(3)])])
    u=np.r_[u,np.zeros(3)]
    A=np.c_[A,np.zeros(len(A))]
    c=np.r_[np.zeros(n),-1.]
    box=box+[(0.,z.TOTAL)]
    return p,A,b,U,u,c,box

def solve_one(name,nd,route,tag,solver,scope):
    from scipy.optimize import linprog
    p,A,b,U,u,c,box=scope
    old=lines(OUT/"求解调用.jsonl");results=lines(OUT/"求解返回.jsonl")
    assert len(old)==len(results)
    existing=[x for x in results if x["key"]==nd and x["package"]==name]
    if existing:
        item=existing[-1]
        if item["status"]==0:
            return item,np.load(OUT/item["vector"])["x"]
        return item,None
    assert name in ("C","D") and sum(x["package"]==name for x in old)<8
    assert sum(x["package"]==name and x["route"]==route for x in old)<4
    if name=="D":assert any(r["package"]=="C" and r["key"]==nd and r["status"]==0 for r in results)
    item=dict(number=len(old)+1,package=name,key=nd,route=route,node=tag,backend=solver,maxiter=500,
              parent=next((r["number"] for r in results if r["package"]=="C" and r["key"]==nd),None),stamp=datetime.now(timezone(timedelta(hours=8))).isoformat())
    append("求解调用.jsonl",item)
    sol=None;start=time.perf_counter()
    try:
        sol=linprog(c,A_eq=A,b_eq=b,A_ub=U,b_ub=u,bounds=box,method=solver,
                    options=dict(maxiter=500,time_limit=25.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
    finally:
        n=None
        if sol is not None and sol.x is not None:
            n=f"{nd}_{name}_原始解.npz"
            np.savez_compressed(OUT/n,x=sol.x)
        returned=dict(**item,status=int(sol.status) if sol is not None else None,
                      iterations=int(sol.nit) if sol is not None else None,
                      vector=n,message=sol.message if sol is not None else "调用中止",elapsed_s=time.perf_counter()-start)
        append("求解返回.jsonl",returned)
    return returned,sol.x if sol is not None and sol.success else None

def physical(result,x,scope,edge,z,ctx):
    p,A,b,U,u,c,box=scope
    v=x[:-1]
    assert len(v)==len(p["obj"])
    w=edge.verify_solution(ctx,p,v)
    forces=arr([k["resultant_N"] for k in w["all_wheels"]])
    asserts=w["metrics"]["checks"]
    lim=w["metrics"]["limits"]
    if mx(forces[1])>0 or mx(forces[:,:2])>0 or mx(w["metrics"]["slot_contact_force"])>0:
        raise RuntimeError("violated frozen zero-load rule")
    assert arr(w["metrics"]["slot_contact_force"]).shape==(1440,3)
    physical=np.concatenate([arr(q["forces_N"]).ravel() for q in w["all_wheels"]])
    assert mx(physical-x[:-2])<1e-12
    center=[]
    for i in KEEP:
        q=w["all_wheels"][i]
        normal=arr(q["forces_N"])[:,2]
        assert all(normal>=0.) and sum(normal)>0 and mx(q["axis_torque_Nm"])<1e-6
        center.append(normal@arr(q["force_points_m"])/sum(normal))
    sig=np.linalg.svd(np.vstack((np.ones((1,3)),arr(center)[:,:2].T/.1)),compute_uv=False)[-1]
    guard=np.sqrt(3.)*(1e-5+2*1e-6/.1+4*z.TOTAL*1e-7/.1)/sig
    lower=forces[list(KEEP),2]-guard
    eq_res=mx(A@x-b);pos_res=max(0.,np.max(U@x-u))
    tau=arr(w["metrics"]["torque"]);margin=CAP-abs(tau)
    tor_err=mx(-(p["matrix"]@v+p["gravity1"])-tau)
    check=bool(w["pass_"] and eq_res<=1e-5 and pos_res<=1e-7 and tor_err<=1e-6 and min(lower)>0 and min(margin)>=0
               and all(val<=lim[k] for k,val in asserts.items()) and w["independent_joint_error"]<=1e-6)
    angle=np.r_[w["angle_deg"],w["curve_deg"]]
    ports=[]
    for s,f in zip("LR",w["corrected_interfaces"]):
        R=arr(f["R_comp_to_world"]);E=arr(f["E_world_m"])
        for tag,where,six,act in (("O1",f["O_comp_m"][0],f["O_on_support"][0],"曲柄及长杆对输出轴端支承"),
                ("O2",f["O_comp_m"][1],f["O_on_support"][1],"曲柄及长杆对输出轴端支承"),
                ("F",f["F_comp_m"],f["F_on_CPE"],"驱动安装及支承对 CPE"),("E",[0,0,0],f["E_on_CPE"],"中间架对 CPE")):
            F,M=arr(six).reshape(2,3)
            ports.append(dict(side=s,port=tag,action=act,point_world_m=E+R@where,F_world_N=R@F,M_about_point_world_Nm=R@M))
    return dict(pass_=check,solver=result,force_world_N=forces,retained_normal_lower_N=lower,
                full_sole_grid=dict(shape=[2,720,3],zero=True),each_WA_L_band_zero=True,wheel_force_error_guard_N=guard,
                model_axis_margins_Nm=margin,signed_torque_Nm=tau,axis_angles_deg=angle,ports=ports,
                control_leg=AXES[np.argmin(margin[:8])],control_curve=AXES[8+np.argmin(margin[8:])],
                min_leg_Nm=min(margin[:8]),min_crank_Nm=min(margin[8:]),same_vector_torque_error_Nm=tor_err,
                equality_residual=eq_res,inequality_violation=pos_res,whole_witness=w)

def d_geometry(g,prev,Q,scope,cranks,z,reconstruct_ctx):
    # Independent raw joint and material check at this same state.
    st=scope[0]["st"]
    gp=np.array([min((arr([x for x in reconstruct_ctx["q"]["profile"][j]])+st["stance"][i])[:,2]) for i,j in enumerate("LR")])
    rf=arr(reconstruct_ctx["card"]["Q_sole_ref"])
    dd=abs(np.diff((st["stance"]-rf)[:,0]))[0]*1000
    dx=(st["st"]["hip"].mean(axis=0)-arr(reconstruct_ctx["card"]["Q_pose_reference"])[[0,1,5]])*1000
    ds=mx(dx-g["ref_offsets"]["body_mm"])
    tol=1e-6
    assert abs(1000*gp[0]-g["g"])<tol and abs(dd-g["d"])<tol and ds<tol
    # Independently verify the displacement relation in physical wheel axes.
    rr=[]
    for w in g["roll"]:
        tag=w["wheel"]; i=WHEELS.index(tag)
        now=arr(g["wheels"][i]["center"]);old=arr(prev["wheels"][i]["center"])
        ax=arr(g["wheels"][i]["axis"])
        rad=g["wheels"][i]["radius"]
        diff_x=(now-old)@np.cross(ax,UP)
        r=diff_x-rad*((g["phase"][tag]-prev["phase"][tag])+w["host_motion_rad"]@ax)
        assert abs(r)<1e-6
        rr.append(dict(wheel=tag,repeat_roll_relation_m=r))
    assert g["from_previous"]["G_bound_mm"][0]>0 and g["from_previous"]["D_bound_mm"][0]>0
    assert g["key"]==g["route"]+"_"+g["node"] and prev["key"]==g["parent"]
    return dict(pass_=True,g_mm=1000*gp[0],d_mm=dd,body_XYZ_original_window_mm=dx,roll_independent=rr,
                matrix_and_check_scope="同姿同轮地约束；独立以刚体原点和实际下表面复核")

def visit(route,tag,t,card,ep,q,Q,prev,k,legacy,z,edge,ctx):
    name=f"{route}_{tag}"
    jp=OUT/f"{name}_关口.json"
    if jp.exists():
        stamp=get(jp)
        gm=get(OUT/f"{name}_B几何.json")
        return (gm,stamp)
    # Fixed target geometry can be restored without creating a new pose id.
    g,st,fc=b_geometry(route,tag,t,card,ep,q,Q,prev,k,legacy,z,edge,ctx)
    C=D=None;reasons=[]
    if g["pass_"]:
        sys0=problem(st,fc,z,ctx)
        _,A,b,U,u,c,box=sys0
        np.savez_compressed(OUT/f"{name}_同点矩阵.npz",A=A,b=b,U=U.toarray(),u=u,c=c,bounds=box,
                            axis_map=sys0[0]["matrix"],gravity=sys0[0]["gravity1"])
        ipm,x=solve_one("C",name,route,tag,"highs-ipm",sys0)
        if x is not None:
            C=physical(ipm,x,sys0,edge,z,ctx)
            out(f"{name}_C主配载.json",C)
        if C is None or not C["pass_"]:reasons.append("C主配载未通过")
        else:
            append("节点顺序.jsonl",dict(event="C_gate",route=route,node=tag,key=name,pass_=True,call=ipm["number"]))
            dg=d_geometry(g,prev,Q,sys0,fc,z,dict(q=q,card=card))
            ds,dx=solve_one("D",name,route,tag,"highs-ds",sys0)
            if dx is not None:
                D=physical(ds,dx,sys0,edge,z,ctx)
                D["independent_geometry"]=dg
                D["cross_backend_max_tau_difference_Nm"]=mx(arr(D["signed_torque_Nm"])-C["signed_torque_Nm"])
                out(f"{name}_D独立复核.json",D)
            if D is None or not D["pass_"]:reasons.append("D独立复核未通过")
    else:reasons.extend(g.get("issues",[g.get("reason","B未通过")]))
    stamp=dict(route=route,node=tag,key=name,parent=prev["key"],B=g["pass_"],
               C=C is not None and C["pass_"],D=D is not None and D["pass_"],reason=reasons,
               B_solver_calls=0,C_call=C["solver"]["number"] if C else None,D_call=D["solver"]["number"] if D else None)
    stamp["passed_all"]=stamp["B"] and stamp["C"] and stamp["D"]
    out(f"{name}_关口.json",stamp)
    append("节点顺序.jsonl",dict(event="node_end",**stamp))
    print(name,stamp["passed_all"],g.get("g"),g.get("d"),flush=True)
    return g,stamp

def run():
    inputs=load_inputs()
    r,refs,q,u,loads,win,k,legacy,z,edge,ctx=inputs
    recorded=OUT/"A_签批回归与路线冻结.json"
    prior=get(recorded) if recorded.exists() else None
    a,ep,st,fc,wheels=package_a(*inputs)
    if prior is not None:
        assert prior["selected"]==a["selected"] and prior["targets_t"]==a["targets_t"],"selected routes changed"
    Q=base_node(q,u,k,a,ep,z,st,fc,wheels,legacy)
    out("Q_输入与载荷键.json",Q|dict(archives=[str(PRE/"C_01_原始解.npz"),str(PRE/"C_02_原始解.npz")]))
    final={}
    for key in a["selected"]:
        pair={}
        t=a["targets_t"][key]
        half,g1=visit(key,"Half",t["Half"],a,ep,q,Q,Q,k,legacy,z,edge,ctx)
        pair["Half"]=g1
        if g1["passed_all"]:
            end,g2=visit(key,"End",t["End"],a,ep,q,Q,half,k,legacy,z,edge,ctx)
            pair["End"]=g2
        else:pair["End"]=None
        final[key]=pair
    r.finish()
    calls=lines(OUT/"求解调用.jsonl");records=lines(OUT/"求解返回.jsonl");events=lines(OUT/"节点顺序.jsonl")
    assert [x["number"] for x in calls]==[x["number"] for x in records]
    physical={x["key"] for x in events if x["event"]=="generate_one_fixed_pose"}
    assert len(physical)<=4
    count=dict(A=0,B=0,C=sum(x["package"]=="C" for x in records),D=sum(x["package"]=="D" for x in records))
    out("执行账与原件终检.json",dict(task=SEAL,state=a["Q"],stops=final,used=count,new_poses=len(physical),
        interval_boxes=0,prior=12367,cumulative=12367+len(calls),certificate=1,whole_machine_promotion=0,
        read_fingerprints=list(r.actual.values()),execution_outputs=records,package_stop="三方联合审核"))

if __name__=="__main__":
    run()

