"""Free-node posture and pressure optimization at the approved 17-node grid."""
import argparse
from functools import lru_cache
import warnings

import numpy as np
from scipy import sparse
from scipy.optimize import least_squares

from r62a_common import *


SCALE=np.array([.16,.20,.38,.22,.16,.14,1.])
OFFSET=np.r_[np.zeros(5),.8,0.]
LOW=np.array([-.28,-.35,-.52,-.26,-.12,.64,0.])
HIGH=np.array([.30,.35,.52,.26,.12,.86,1.])
PATCH_LIMITS=np.array([[-.145,-.045],[.025,.045]])


def archive_path(case,start):
    pairs="fixed" if case["diagnostic"] else ("coupled" if case["record"].get("compact") else "nominal")
    inputs=csv_rows(OLD/"R6-2_卸载局部补偿逐帧.csv")
    vals=[r for r in inputs if r["id"]==case["record"]["id"] and r["pair_case"]==pairs
          and r["status"]=="pointwise_pass" and r.get("coupled_forces_N")]
    if not vals:
        raise ValueError(f"Missing archived local seed for {case['id']}")
    vals.sort(key=lambda r:int(r["step"]))
    bodies=np.asarray([json.loads(r["body_pose"]) for r in vals])
    loads=np.asarray([json.loads(r["coupled_forces_N"])[0][0][2]/TOTAL for r in vals])
    # Preserve absolute historical poses away from the new E0. Fade the new
    # start offset smoothly so the new alignment is never moved at frame zero.
    old_t=np.arange(len(vals),dtype=float)/(len(vals)-1)
    u=np.linspace(0.,1.,17)
    body=np.array([np.interp(u,old_t,bodies[:,k]) for k in range(6)]).T
    body+=(1.-u)[:,None]**2*(start-bodies[0])
    body[0]=start
    return np.clip(np.c_[body,np.interp(u,old_t,loads)],LOW,HIGH),len(vals)


def vertical_wrench(st,left_share):
    N=np.array([left_share,1.-left_share])*TOTAL
    pressure_center_numerator=[]
    torques=-(st["st"]["gravity"].ravel()+st["extra"])
    vertical=np.array([0.,0.,1.])
    axes_xy=np.cross(np.eye(3)[:2],vertical).T
    for j in range(2):
        sole_xy=np.r_[st["stance"][j,:2],0.]
        ax=st["axes"][j,:2]
        force=N[j]*vertical
        about_axis=np.einsum("ij,ij->i",ax,np.cross(sole_xy-st["base"][j,:2],force))
        xyF=np.linalg.solve(ax@axes_xy,st["goal"][j]-about_axis)
        pressure_center_numerator.append(xyF)
        moment_E=np.cross(sole_xy-st["E"][j],force)+[xyF[1],-xyF[0],0.]
        v=st["st"]
        torques[j*4:j*4+4]-=v["dec"][j]@(v["J"][j,3].T@force+v["AA"][j].T@moment_E)
    Q=np.asarray(pressure_center_numerator)
    com_need=st["st"]["cg"][:2]-(N@st["stance"][:,:2]+Q.sum(0))/TOTAL
    cop_def=np.r_[np.maximum(0.,N[:,None]*PATCH_LIMITS[0]-Q).ravel(),
                  np.maximum(0.,Q-N[:,None]*PATCH_LIMITS[1]).ravel()]
    return com_need,cop_def,torques


def predicted_postures(seed,design,sc,feet,top,laws,neutral,budget,*,nfev=8,goal=.025,terminal_weight=1.8):
    base=seed.copy()
    @lru_cache(maxsize=1024)
    def by_pose(x):
        return pose_state(design,sc,feet,x,top,laws,neutral)

    def per_node(row,ref,prior):
        body=row[:6]
        st=by_pose(tuple(body))
        if st is None:
            return np.r_[np.full(36,30.),(row-ref)/SCALE,(row-prior)/SCALE]
        try:
            cm,cp,tau=vertical_wrench(st,row[6])
        except (ValueError,np.linalg.LinAlgError):
            return np.r_[np.full(36,30.),(row-ref)/SCALE,(row-prior)/SCALE]
        limits=np.r_[80.*cm,cp/2.,
                    np.maximum(0.,abs(tau)-11.08)/.6,
                    np.maximum(0.,abs(st["motor_deg"])-49.7).ravel()/1.,
                    np.maximum(0.,abs(st["theta_deg"]-90.)-9.80).ravel()/.4,
                    np.maximum(0.,abs(np.rad2deg(st["angles"][:,0]))-29.8)/2.,
                    np.maximum(0.,abs(np.rad2deg(st["angles"][:,2]))-.048)/.08]
        extras=np.r_[max(0.,st["closure_m"]-5.e-5)/1e-4,
                     max(0.,.003-st["wheel_gaps"].min())/.003]
        result=np.r_[limits,extras,.14*(row-ref)/SCALE,.30*(row-prior)/SCALE]
        return np.where(np.isfinite(result),result,30.)

    # This preconditioner uses a vertical resultant approximation. Every
    # accepted trajectory is then certified with the finite-area traction LP.
    def residual(encoded):
        nodes=np.vstack((base[0],encoded.reshape(16,7)*SCALE+OFFSET))
        blocks=[per_node(nodes[i],base[i],nodes[i-1]) for i in range(1,17)]
        return np.r_[np.concatenate(blocks),terminal_weight*(nodes[-1,6]-goal)]

    initial=(base[1:]-OFFSET)/SCALE
    probe=residual(initial.ravel())
    block_size=(len(probe)-1)//16
    assert block_size==50 and all(np.isfinite(probe))
    rows=sparse.lil_matrix((len(probe),112),dtype=bool)
    for i in range(16):
        rows[i*block_size:(i+1)*block_size,max(0,(i-1)*7):(i+1)*7]=True
    rows[-1,-1]=True
    fit=budget.run("pose_wrench_sparse_least_squares",least_squares,residual,initial.ravel(),
                   bounds=(np.tile((LOW-OFFSET)/SCALE,16),np.tile((HIGH-OFFSET)/SCALE,16)),
                   jac_sparsity=rows.tocsr(),max_nfev=nfev,ftol=5e-5,gtol=5e-5,xtol=5e-5)
    return np.vstack((base[0],fit.x.reshape(16,7)*SCALE+OFFSET)),dict(
        outer_solver_status=fit.status,outer_evaluations=fit.nfev,
        predictor_cost=float(fit.cost),predictor_target_frac=goal,predictor_terminal_weight=terminal_weight)


def contract(nodes,start,factor):
    a=nodes.copy()
    a[:,:6]=start+factor*(a[:,:6]-start)
    return a


def strict_frame(st,design,budget,first=False,terminal_zero=False):
    status=strict_geometry(st)
    if status:
        return status,None,None,None
    thresholds=[(0,0,5.),(1,0,5.)] if first else ([(0,0,0.)] if terminal_zero else ())
    system=base_system(st,design,targets=thresholds)
    if system is None:
        return "pressure_model",None,None,None
    with_objective=system if first else left_objective(system)
    result=lp(with_objective,budget)
    metrics=stable_solution(system,result)
    return ("pointwise_pass" if metrics is not None else f"LP_{result.status}",system,metrics,result)


def load_delta(metrics,times):
    if len(metrics)<2:
        return 0.,True
    change=abs(np.diff(np.asarray([m["forces_N"] for m in metrics]),axis=0))
    return float(change.max()),bool(np.all(change<=220.*np.diff(times)[:,None,None,None]+1.e-7))


def validate(case,top,label,nodes,laws,neutral,budget,*,allow_joint=True,times=TIME):
    design,sc,feet=from_case(case)
    raw=[]
    valid=[]
    matrices=[]
    last_result=None
    for i,(pose,t) in enumerate(zip(nodes,times)):
        st=pose_state(design,sc,feet,pose[:6],top,laws,neutral)
        status,sys,metrics,result=strict_frame(st,design,budget,i==0)
        row=dict(case_id=case["id"],topology=top,path_id=label,step=i,
                 time_s=float(t),status=status,body_pose=pose[:6],predicted_left_N=TOTAL*pose[6])
        row.update({k:v for k,v in pose_data(st).items() if k!="body_pose"})
        if result is not None:
            row.update(solver_status=int(result.status),solver_message=str(result.message))
        if metrics is None:
            raw.append(row)
            break
        last_result=result
        matrices.append(sys)
        valid.append(metrics)
        row.update(metrics)
        raw.append(row)
    if not valid:
        return dict(path_id=label,valid_frames=0,last_event=None,first_fail=0),raw
    delta,rate_pass=load_delta(valid,times[:len(valid)])
    joint_status=None
    witness="exact_per_frame_min_with_joint_rate_verification" if rate_pass else None
    if not rate_pass and allow_joint:
        # Use the full pressure LP on the assembled sequence. If a numerical
        # solver reaches its time limit, preserve the pointwise data.
        with pressure_time_limit(18.):
            solution,checked=joint_lp(matrices,times[:len(valid)],budget)
        joint_status=int(solution.status)
        if checked is not None:
            delta,rate_pass=load_delta(checked,times[:len(checked)])
            if rate_pass:
                valid=checked
                witness="exact_coupled_pressure_LP"
    if rate_pass:
        for row,metrics in zip(raw,valid):
            row["joined"]=True
            row["joined_left_N"]=metrics["forces_N"][0][0][2]
            row["joined_right_N"]=metrics["forces_N"][1][0][2]
            row["joined_metrics"]=metrics
    last_N=valid[-1]["forces_N"][0][0][2] if rate_pass else None
    terminal_all=len(valid)==len(times)
    left_vector=np.asarray(valid[-1]["forces_N"][0][0])
    e1=bool(terminal_all and rate_pass and max(abs(left_vector))<=1e-5)
    return dict(path_id=label,valid_frames=len(valid),verified_through=len(valid)-1 if rate_pass else None,
                last_event="E1" if e1 else ("E0" if rate_pass else None),
                first_fail=None if terminal_all else len(valid),fail_status=None if terminal_all else raw[-1]["status"],
                joined_frames=len(valid) if rate_pass else 0,joint_solver_status=joint_status,
                joint_proof=witness,max_neighbor_force_delta_N=delta,last_joined_left_N=last_N,
                last_joined_right_N=valid[-1]["forces_N"][1][0][2] if rate_pass else None,
                terminal_left_N=last_N if terminal_all else None,E1_pass=e1),raw


@contextmanager
def pressure_time_limit(seconds):
    original=m.linprog
    def limited(*args,**kw):
        kw["options"]={**kw.get("options",{}),"time_limit":seconds}
        return original(*args,**kw)
    with patch.object(m,"linprog",limited):
        yield


def write_incremental(path,items):
    with path.open("a",encoding="utf-8") as h:
        for item in items:
            h.write(json.dumps(item,ensure_ascii=False,allow_nan=False,default=json_default)+"\n")


def choose_start(neutral,tilted,case,top):
    key=case["id"]
    hit=next(x for x in neutral if (x["case_id"],x["topology"])==(key,top))
    if hit["E0_pass"]:
        return np.asarray(hit["pose"]),("legacy_wide_foot" if case["diagnostic"] else "horizontal_E0")
    possible=next((x for x in tilted if (x["case_id"],x["topology"])==(key,top) and x.get("E0_pass")),None)
    if possible:
        return np.asarray(possible["pose"]),"aligned_E0_about_OO_axis"
    return None,"E0_blocked"


def search_case(case,top,start,laws,neutral,budget,*,extra=False):
    design,sc,feet=from_case(case)
    seed,narchive=archive_path(case,start)
    results=[]
    raw=[]
    if extra:
        old=log(HERE/"R62A_路径逐节点原始.jsonl")
        best_summary=min((r for r in log(HERE/"R62A_路径搜索实时摘要.jsonl")
                          if r["case_id"]==case["id"] and r["topology"]==top and r.get("terminal_left_N") is not None),
                         key=lambda r:r["terminal_left_N"],default=None)
        if best_summary is not None:
            prev=[r for r in old if (r["case_id"],r["topology"],r["path_id"])==
                  (case["id"],top,best_summary["path_id"])]
            if len(prev)==17:
                seed=np.asarray([r["body_pose"]+[r["joined_left_N"]/TOTAL] for r in prev])
    old={x.get("path_id"):x for x in log(HERE/"R62A_路径搜索实时摘要.jsonl")
         if x["case_id"]==case["id"] and x["topology"]==top}
    def visit(tag,nodes,predictor=None):
        title=("extra_" if extra else "first_")+tag
        if title in old:
            return old[title],[]
        outcome,track=validate(case,top,title,nodes,laws,neutral,budget)
        outcome.update(case_id=case["id"],topology=top,archive_prefix_frames=narchive,
                       predictor=predictor,extra=extra)
        results.append(outcome)
        raw.extend(track)
        write_incremental(HERE/"R62A_路径搜索实时摘要.jsonl",[outcome])
        write_incremental(HERE/"R62A_路径逐节点原始.jsonl",track)
        print(case["id"],top,title,outcome.get("valid_frames"),outcome.get("terminal_left_N"),
              outcome.get("last_joined_left_N"),outcome.get("fail_status"),flush=True)
        return outcome,track

    if not extra:
        visit("archive_contract_0p75",contract(seed,start,.75))
    if budget.count-budget.start_count+5>=budget.candidate_cap:
        return
    predictor,info=predicted_postures(seed,design,sc,feet,top,laws,neutral,budget,
                                      nfev=9 if extra else 7,goal=0. if extra else .025,
                                      terminal_weight=5.5 if extra else 1.8)
    outcome,track=visit("free_17_nodes",predictor,info)
    if outcome.get("E1_pass") or budget.count-budget.start_count+20>=budget.candidate_cap:
        return
    # Keep all intermediate nodes independently optimized; the scalar here
    # shrinks the trial change towards the admissible E0, preserving its pose.
    factor=.75 if outcome.get("valid_frames",0)>8 else .54
    if extra:
        midpoint=seed+factor*(predictor-seed)
        visit(f"verified_seed_trust_{factor}",midpoint,info)
    else:
        visit(f"contract_free_nodes_{factor}",contract(predictor,start,factor),info)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extra",action="store_true")
    parser.add_argument("--suffix",default="")
    parser.add_argument("--only",choices=tuple(x[0] for x in SPECS))
    args=parser.parse_args()
    budget=Ledger("main",("追加_" if args.extra else "首轮_")+(args.only or "all")+args.suffix)
    if not args.only:
        prefix="R62A_追加路径执行登记" if args.extra else "R62A_路径执行登记"
        dump(prefix+args.suffix+".json",metadata())
    zero=load(HERE/"R62A_E0验收.json")
    pitched=load(HERE/"R62A_E0对位俯仰试案.json")
    caps=[400,400,250,250,200] if args.extra else [150]*5
    with free_roll_model(),warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Gimbal lock detected.*")
        laws,neutral=d.setup()
        for (key,case),cap in zip(sources().items(),caps):
            if args.only and key!=args.only:
                continue
            for top in TOPO:
                start,origin=choose_start(zero,pitched,case,top)
                if start is None:
                    continue
                allowed=budget.remaining_case(key,cap)
                if top==TOPO[0]:
                    allowed=allowed//2
                if allowed<5:
                    continue
                budget.select(f"{key}/{top}/{'extra' if args.extra else 'first'}",allowed)
                try:
                    search_case(case,top,start,laws,neutral,budget,extra=args.extra)
                except m.BudgetLimit as err:
                    write_incremental(HERE/"R62A_路径搜索实时摘要.jsonl",[
                        dict(case_id=key,topology=top,status="budget_stop",extra=args.extra,reason=str(err))])
                print(key,top,origin,"ledger",budget.count,flush=True)


if __name__=="__main__":
    main()