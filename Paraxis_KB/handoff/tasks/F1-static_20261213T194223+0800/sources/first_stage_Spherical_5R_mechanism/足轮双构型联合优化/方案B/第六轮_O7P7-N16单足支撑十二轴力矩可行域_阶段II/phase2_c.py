"""Signed six-variable local pose study with fixed, finite trial order."""
from phase2_b import *
from scipy.optimize import OptimizeResult

AXES=["x","y","z","phix","phiy","phiz"]
BASE_SIG=np.array([1.,1.,-1.,1.,1.,1.])
REFLECT=np.array([1.,-1.,1.,-1.,1.,-1.])
def trial_pose(anchor,d):
    return nr.shifted(anchor,np.asarray(d))
def contact_margin(k):
    z=j(WIT/(k+".json"))["contact"]
    return 1.-max(z["max_pressure"]/80,z["max_face"])
def load_witness(key):
    return j(WIT/(key+".json"))
def world_shift(off_a, off_b, t):
    p=Rotation.from_rotvec(np.deg2rad(off_a[3:]))
    q=Rotation.from_rotvec(np.deg2rad(off_b[3:]))
    rot=Rotation.from_rotvec(t*(q*p.inv()).as_rotvec())*p
    return np.r_[(1.-t)*off_a[:3]+t*off_b[:3],np.rad2deg(rot.as_rotvec())]/[3.,3.,3.,.25,.25,.25]
def conservative_band(p):
    # Same validated local map tolerances as the fixed-pose propagation.
    return max(np.max((np.abs(independent_wrench_map(p)[int(p["side"]=="R")])@np.r_[[1e-5]*3,[1e-6]*3]+1.0002e-6)/CAPS),1e-7)

def trial(ctx,side,fi,sub,key,d,trial_type,parent=None,margin_ref=None):
    src=srcrow(side,fi)
    x=trial_pose(np.asarray(src["anchor"]),d)
    p,issue,_=problem(ctx,side,fi,x)
    base=dict(side=side,frame=fi,key=key,increment=d,source=src["token"],pose=x,
              anchor=src["anchor"],sub=sub,parent=parent,kind=trial_type,
              status="geometry" if p is None else None,why=issue,passed=False,call=None)
    if p is None:
        save(key+".json",base)
        return base
    if fi<64:
        data=lp_data(p,"m")
    else:
        data=lp_data(p,"pressure")
    sol,no=call_lp(data,("C",side,sub,fi,key),kind=trial_type,parent=parent,
                 initial=dict(pose=x,anchor=src["anchor"],nominal_source=src["token"],algorithm="cold LP with finite bounds"))
    base.update(status=int(sol.status),call=no)
    if sol.success and raw_feasible(data,sol.x):
        x=sol.x.copy()
        if fi>=64:x[-1]=0.
        w=witness(p,x,key,"C",extra=dict(kind=trial_type,parent=parent,call=no),require_capacity=True)
        margin=float(np.min(1.-abs(w["result"]["torque"])/CAPS))
        # If this is a candidate regime, retain the shortest separately verified
        # comparison interval from the wrench coefficient bound.
        err=conservative_band(p)
        cc=w["contact"]; tors=w["result"]["torque"]
        joint=1.-max(cc["max_pressure"]/80,cc["max_face"])
        q=j(OUT/f"B_{side}_{fi:03}_联合域与接触.json") if fi in (64,80) else None
        diff=None if q is None else margin-q["m0"]
        ref=0. if q is None else q["m0"]-q["m0_lower"]
        base.update(passed=w["pass_"],margin=margin,offset=w["offset_world_mm_deg"],
                    capacity_ok=w["axis_capacity_pass"],norm_pose_change=float(np.linalg.norm(d)),
                    pressure=cc["max_pressure"],rho=cc["max_face"],joint_margin=joint,witness=key,
                    min_cop=min(z["edge_mm"] for z in w["result"]["cop"] if z is not None),
                    leg_peak=maxabs(tors[:8]),ankle_peak=maxabs(tors[8:]),control_axis=NAMES[int(np.argmax(abs(tors)/CAPS))],
                    strong_fz=w["result"]["force_world_by_contact_role"][int(side=="R"),0,2],
                    weak_fz=w["result"]["force_world_by_contact_role"][1-int(side=="R"),0,2],
                    min_margin_uncertainty=err,improvement=diff,
                    improvement_lower=None if diff is None else diff-err-ref,
                    why=None if w["pass_"] else "容量或独立硬约束未达标",
                    max_interface_force_N=max(maxabs(f["F_on_CPE"][:3]) for f in w["result"]["support"]))
    elif sol.success:
        base["why"]="原始可行残差超过复核阈值"
    else:
        base["why"]=str(sol.message)
    save(key+".json",base)
    return base

def rank_option(entry,tie_eps=2.e-6):
    return (entry["margin"],entry["joint_margin"],-entry["norm_pose_change"])
def best_of(rows):
    viable=[x for x in rows if x["passed"]]
    if not viable:return None
    peak=max(e["margin"] for e in viable)
    tied=[e for e in viable if e["margin"]+2.e-6>=peak]
    return max(tied,key=lambda e:(e["joint_margin"],-e["norm_pose_change"]))
def baseline(side,k):
    m=j(OUT/f"B_{side}_{k:03}_联合域与接触.json")
    return dict(key=f"A_{side}_{k:03}",witness=f"A_{side}_{k:03}",passed=True,
                increment=np.zeros(6),offset=np.zeros(6),norm_pose_change=0.,
                margin=m["m0"],joint_margin=m["joint_contact_margin"]["interval"][0],improvement_lower=0.)

def run_event(ctx,side,fi):
    if not j(OUT/f"B_{side}_{fi:03}_联合域与接触.json")["opened"]:
        return dict(status="固定姿态关口未放行",selected=None)
    label=f"C_{side}_{fi:03}"
    sign=np.ones(6) if side=="L" else REFLECT
    directs=np.eye(6)*(sign*BASE_SIG*.5)[:,None]
    trials=[]
    start=baseline(side,fi)
    for k,d in enumerate(directs):
        trials.append(trial(ctx,side,fi,"seed",f"{label}_初筛_{AXES[k]}",d,"初筛"))
    initial=best_of([start]+trials)
    active=[]
    def local_search(parent):
        # One actual outer optimization, a deterministic best-of-7 stencil.
        # The six reflections are relative to the original anchor, not to a
        # carried pose. The final possible probe combines previously evaluated directions.
        for k,d in enumerate(-directs):
            active.append(trial(ctx,side,fi,"joint",f"{label}_反向_{AXES[k]}",d,"外层子点",parent))
        improved=sorted((e for e in trials+active if e["passed"] and e["margin"]>start["margin"]+2e-6),
                        key=rank_option,reverse=True)
        enabled=np.sign(initial["increment"])!=0
        used=[np.asarray(initial["increment"])] if np.any(enabled) else []
        for e in improved:
            inc=np.asarray(e["increment"])
            if not any(np.any(inc*d!=0.) for d in used):
                used.append(inc)
            if len(used)>=3:break
        combo=np.sum(used,axis=0) if len(used)>=2 else None
        if combo is not None and not any(np.array_equal(combo,e["increment"]) for e in trials+active):
            active.append(trial(ctx,side,fi,"joint",f"{label}_联合步",combo,"外层子点",parent))
        best=best_of([initial]+active)
        return OptimizeResult(x=np.asarray(best["increment"]),status=0,nit=len(active),message=best["key"])
    opt,num=consume("C",side,"joint",fi,label+"_外层","外层有限优化",local_search,initial=initial["key"],maxiter=7)
    selected=best_of([start]+trials+active)
    candidate=selected if selected.get("improvement_lower",0.)>.001 else None
    return dict(status="取得明确改善" if candidate else "有限搜索无明确改善",
                baseline=start,seed=trials,outer=num,trials=active,best=selected,selected=candidate)

def final_link(ctx,side,choices):
    lo=choices[64]["selected"]
    hi=choices[80]["selected"]
    if lo is None and hi is None:
        return dict(passed=False,reason="两个端点均无明确改善候选",rows=[])
    rows=[]
    first=np.asarray(lo["offset"] if lo else np.zeros(6))
    last=np.asarray(hi["offset"] if hi else np.zeros(6))
    jobs=[63.5,64,65,66,79,80]
    if lo is not None and hi is not None:
        jobs += [72,68,76]
    for fi in jobs:
        a=(fi-64.)/16.
        d=np.zeros(6) if fi==63.5 else world_shift(first,last,a)
        key=f"C_{side}_接续_{str(fi).replace('.','p')}"
        rows.append(trial(ctx,side,fi,"joint",key,d,"接续"))
    jump=[]
    order=sorted(rows,key=lambda z:z["frame"])
    for previous,current in zip(order,order[1:]):
        if not previous["passed"] or not current["passed"]:continue
        gp,gc=(np.asarray(load_witness(u["witness"])["contact"]["grid"]).reshape(2,720,3) for u in (previous,current))
        jump.append(dict(segment=[previous["frame"],current["frame"]],max_world_component_N=np.max(abs(gc-gp),axis=1),
                         weak_N_delta=current["weak_fz"]-previous["weak_fz"]))
    required_complete=all(q["passed"] for q in rows)
    return dict(passed=required_complete,reason="所有规定有限检查点通过" if required_complete else "至少一接续点失配或未决",
                rows=rows,adjacent=jump,scope="063.5沿用原锚及分载，064弱足贴地，065及后续弱足完全离地；仅有限节点")

def execute_C(ctx):
    bundle={}
    for sd in "LR":
        out={fi:run_event(ctx,sd,fi) for fi in (64,80)}
        join=final_link(ctx,sd,out)
        bundle[sd]=dict(events=out,link=join)
        save(f"C_{sd}_局部候选和接续.json",bundle[sd])
    return bundle
