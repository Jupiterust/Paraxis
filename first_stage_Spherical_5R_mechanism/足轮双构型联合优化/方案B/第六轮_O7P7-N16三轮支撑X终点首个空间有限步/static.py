"""C IPM and D DS at fixed geometry, with an append-only physical call ledger."""
from geometry import *
from scipy import sparse
from scipy.optimize import linprog
from datetime import datetime,timezone,timedelta
from types import SimpleNamespace

def lp_problem(st,feet,z,ctx):
    m=z.m
    prev=m.hp.n.m.foot.reference
    def unused(chart,law):
        assert law is None
        return np.zeros(2),np.zeros((2,4))
    try:
        m.hp.n.m.foot.reference=unused
        p=m.prepare(st,ctx,feet,("W","WA"))
    finally:m.hp.n.m.foot.reference=prev
    U=p["ub"];u=p["u"];A=p["eq"];b=p["b"];n=len(p["obj"])
    box=list(p["bounds"]);per=np.zeros((4,n))
    ledger=[]
    for i,(side,role,band,point,_) in enumerate(p["system"]["points"]):
        wheel=2*side+role-1
        assert wheel in KEEP and role in (1,2) and abs(point[2])<=1e-7
        box[3*i:3*i+3]=[(0.,0.),(0.,0.),(0.,z.TOTAL)];per[wheel,3*i+2]=1.
        ledger.append(dict(wheel=RNAMES[wheel],side="LR"[side],band=band,world_point=point))
    assert [q["wheel"] for q in ledger]==["WM-L","WM-R"]+["WA-R"]*4
    U=sparse.vstack((sparse.hstack((U,sparse.csr_matrix((U.shape[0],1)))),
                   sparse.csr_matrix(np.c_[-per[list(KEEP)],np.ones(3)])),format="csr")
    u=np.r_[u,np.zeros(3)];A=np.c_[A,np.zeros(len(A))];c=np.r_[np.zeros(n),-1.]
    box=box+[(0.,z.TOTAL)]
    mats=dict(A=A,b=b,U=U.toarray(),u=u,c=c,box=ar(box),motor=p["matrix"],gravity=p["gravity1"])
    path=OUT/"CD_同点力学矩阵.npz"
    if path.is_file():
        with np.load(path) as past:
            assert all(np.array_equal(past[q],vv) for q,vv in mats.items())
    else:np.savez_compressed(path,**mats)
    out("C_轮带力变量索引.json",ledger)
    return p,A,b,U,u,c,box

def call(pack,method,sys_):
    p,A,b,U,u,c,box=sys_
    log=lines("求解调用.jsonl");ret=lines("求解返回.jsonl")
    assert len(log)==len(ret)
    matches=[x for x in ret if x["pack"]==pack]
    if matches:
        it=matches[0]
        assert len(matches)==1 and it["method"]==method and it["point_key"]==KEY
        assert it["geometry_sha"]==h((OUT/"B_唯一端点四项改善与滚动.json").read_bytes()) and it["input_matrix_sha"]==h((OUT/"CD_同点力学矩阵.npz").read_bytes())
        ans=SimpleNamespace(success=it["status"]==0,
            x=np.load(OUT/it["raw"])["x"] if it["raw"] is not None else None,message=it["message"])
        return it,ans
    assert not log if pack=="C" else read("C_唯一端点主配载.json")["pass_"]
    n=len(log)+1
    f=OUT/"CD_同点力学矩阵.npz"
    call0=dict(call=n,pack=pack,point_key=KEY,parent=None if not log else log[0]["call"],contact_mode="K012",
           geometry_sha=h((OUT/"B_唯一端点四项改善与滚动.json").read_bytes()),input_matrix_sha=h(f.read_bytes()),
           method=method,physical_limit=2 if pack=="C" else 1,
           leading_available=2 if pack=="C" else 1,maxiter=500,time_limit_s=25.,timestamp_Beijing=datetime.now(timezone(timedelta(hours=8))).isoformat())
    append("求解调用.jsonl",call0)
    ans=None
    try:
        ans=linprog(c,A_eq=A,b_eq=b,A_ub=U,b_ub=u,bounds=box,method=method,
                     options=dict(maxiter=500,time_limit=25.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
    finally:
        raw=None
        if ans is not None and ans.x is not None:
            raw=f"{pack}_同点原始向量.npz";np.savez_compressed(OUT/raw,x=ans.x)
        it=dict(**call0,status=None if ans is None else int(ans.status),iterations=None if ans is None else int(ans.nit),
                 raw=raw,message="调用中止" if ans is None else ans.message,
                 maximum_eq_residual=None if raw is None else mx(A@ans.x-b))
        append("求解返回.jsonl",it)
    return it,ans

def evidence(c,x,sys_,z,edge,ctx,geo):
    p,A,b,U,u,cc,box=sys_
    j=x[:-1]
    w=edge.verify_solution(ctx,p,j)
    ww=w["all_wheels"];F=ar([x["resultant_N"] for x in ww])
    normal_grid=np.asarray(w["metrics"]["slot_contact_force"])
    assert normal_grid.shape==(1440,3) and mx(normal_grid)==0
    w["full_contact"]=z.a2.contact_checks(dict(cell=np.arange(1440)),np.r_[normal_grid.ravel(),0.])
    assert mx(w["full_contact"]["grid"])==0
    assert mx(F[:,:2])==0 and mx(F[1])==0
    assert mx(np.concatenate([ar(v["forces_N"]).ravel() for v in ww])-j[:-1])<1e-12
    for i in KEEP:
        assert mx(ar(ww[i]["force_points_m"])-geo["end_wheels"][i]["contact_xyz_m"])<1e-12
    effective=[]
    for i in KEEP:
        q=ww[i]; fz=ar(q["forces_N"])[:,2]
        effective.append(fz@ar(q["force_points_m"])/sum(fz))
    s=np.linalg.svd(np.r_[np.ones((1,3)),ar(effective)[:,:2].T/.1],compute_uv=False)[-1]
    err=np.sqrt(3)*(1e-5+2*1e-6/.1+4*z.TOTAL*1e-7/.1)/s
    lo=F[list(KEEP),2]-err
    limits=w["metrics"]["limits"];metrics=w["metrics"]["checks"]
    tau=ar(w["metrics"]["torque"]);angles=np.r_[w["angle_deg"],w["curve_deg"]]
    rsv=np.r_[[11.16]*8,[10.]*4]-abs(tau)
    eye=mx(-(p["matrix"]@j+p["gravity1"])-tau)
    eq=mx(A@x-b);ine=np.max(U@x-u,initial=0.)
    bnd=np.max(np.r_[ar(box)[:,0]-x,x-ar(box)[:,1]],initial=0.)
    ps=bool(w["pass_"] and all(metrics[q]<=limits[q] for q in metrics) and min(lo)>0 and min(rsv)>=0 and
             eye<=1e-6 and eq<=1e-5 and max(ine,bnd)<=1e-7 and w["independent_joint_error"]<=1e-6 and
             all(abs(q["axis_torque_Nm"])<=1e-6 for q in ww))
    ports=[]
    for s,n in zip("LR",w["corrected_interfaces"]):
        R=ar(n["R_comp_to_world"]);E=ar(n["E_world_m"])
        for tag,q,v,act in (("O1",n["O_comp_m"][0],n["O_on_support"][0],"曲柄和有质量杆作用在输出轴支承"),
          ("O2",n["O_comp_m"][1],n["O_on_support"][1],"曲柄和有质量杆作用在输出轴支承"),
          ("F",n["F_comp_m"],n["F_on_CPE"],"安装与支承对 CPE"),("E",np.zeros(3),n["E_on_CPE"],"中间架对CPE")):
            f,m=ar(v).reshape(2,3)
            ports.append(dict(side=s,port=tag,action=act,point_world_m=E+R@q,force_world_N=R@f,moment_at_point_world_Nm=R@m))
    axes=[dict(axis=name,theta_deg=x1,tau_Nm=x2,margin_Nm=x3) for name,x1,x2,x3 in zip(NAMES,angles,tau,rsv)]
    return dict(pass_=ps,call=c,three_wheel_lower_N=lo,wheel_f_N=F,wheel_lower_guard_N=err,
         zero_sole_load_shape=[2,720,3],WA_L_each_zero=True,legs_axes=axes,ports=ports,raw_model_witness=w,
         float_and_part_residual=metrics,eq=eq,ineq=ine,numeric_bound_violation=bnd,independent_force_to_motor_error_Nm=eye,
         model_total_mass_and_CG=p["mass"][1],leg_strict=min(axes[:8],key=lambda v:v["margin_Nm"]),
         crank_strict=min(axes[8:],key=lambda v:v["margin_Nm"]))

def solve_C_D(sys_,z,edge,ctx,geo,ind):
    C,x=call("C","highs-ipm",sys_)
    cene=evidence(C,x.x,sys_,z,edge,ctx,geo) if x.success else dict(pass_=False,call=C)
    out("C_唯一端点主配载.json",cene)
    if not cene["pass_"]:return cene,None
    D,ds=call("D","highs-ds",sys_)
    dene=evidence(D,ds.x,sys_,z,edge,ctx,geo) if ds.success else dict(pass_=False,call=D)
    if dene["pass_"]:
        dene.update(independent_geometry=ind,
             cross_backend_full_vector_delta=mx(x.x-ds.x),
             cross_backend_wheel_group_delta_N=mx(cene["wheel_f_N"]-dene["wheel_f_N"]),
             proof="不要求冗余胎带力一致，两份完整向量各自验矩阵及独立虚功")
    out("D_独立配载.json",dene)
    if dene["pass_"]:
        tab("CD_十二轴角度与力矩.csv",[dict(pack=pack,**v) for pack,data in (("C",cene),("D",dene)) for v in data["legs_axes"]])
        tab("CD_两结果六维扳手.csv",[dict(pack=pack,**v) for pack,data in (("C",cene),("D",dene)) for v in data["ports"]])
    return cene,dene

