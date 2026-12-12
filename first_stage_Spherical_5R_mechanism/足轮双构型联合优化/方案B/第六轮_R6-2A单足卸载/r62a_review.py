"""Independent pressure attribution and 33-node checks for the R6-2A witnesses."""
import argparse
import warnings

import numpy as np
from r62a_common import *
from r62a_path import validate,write_incremental
from r62a_stance import attribution


def better(x):
    # A complete physical trajectory is preferred over a prefix. Within each
    # category use the smallest witnessed residual on the unloaded foot.
    left=x.get("terminal_left_N")
    if left is not None:
        return (0,left,-x.get("joined_frames",0))
    return (1,-x.get("joined_frames",0),x.get("last_joined_left_N") if x.get("last_joined_left_N") is not None else np.inf)


def selected_by_topology(summary):
    result={}
    for row in summary:
        if "path_id" not in row:
            continue
        key=row["case_id"],row["topology"]
        if key not in result or better(row)<better(result[key]):
            result[key]=row
    return result


def geometry_deficit(st):
    if st is None:
        return {}
    theta=abs(st["theta_deg"]-90.)
    j,k=np.unravel_index(int(theta.argmax()),theta.shape)
    motors=abs(st["motor_deg"])
    a=int(motors.argmax())
    return dict(max_tilt_deg=float(theta[j,k]),tilt_leg=("L","R")[j],tilt_group=int(k+1),
                tilt_excess_deg=max(0.,float(theta[j,k])-10.),max_active_deg=float(motors[a]),
                active_channel=a+1,active_excess_deg=max(0.,float(motors[a])-50.),
                minimum_ground_margin_mm=float(st["wheel_gaps"].min()*1000.),
                closure_mm=float(st["closure_m"]*1000.))


def diagnostics(best,matches):
    book=sources()
    budget=Ledger("diagnostic","临界帧")
    result=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for key,val in best.items():
            case=book[key[0]]
            design,sc,feet=from_case(case)
            path=matches[(key[0],key[1],val["path_id"])]
            frame=path[-1]
            st=pose_state(design,sc,feet,frame["body_pose"],key[1],laws,neutral)
            geom=strict_geometry(st)
            row=dict(case_id=key[0],topology=key[1],path_id=val["path_id"],step=frame["step"],
                     geometry_status=geom,observed_status=frame["status"],**geometry_deficit(st),
                     **pose_data(st))
            if geom is None:
                budget.select(f"{key[0]}/{key[1]}/critical",14)
                # Attribute true zero-load at a completed terminal. At an
                # earlier failure diagnose the observed double-foot state.
                targets=[(0,0,0.)] if frame["step"]==16 else []
                system=base_system(st,design,targets=targets)
                if system is not None:
                    fit=lp(system,budget)
                    row["strict_status"]=int(fit.status)
                    row["test_kind"]="zero_load_E1" if targets else "observed_frame_contact"
                    if fit.success:
                        row["strict_witness"]=stable_solution(system,fit)
                    else:
                        row["variants"]=attribution(case,key[1],st,budget,targets)
            if frame.get("joined"):
                row["normal_left_N_before_change"]=frame["joined_left_N"]
            result.append(row)
            print("checkpoint",key,frame["step"],geom,row.get("strict_status"),flush=True)
    dump("R62A_临界帧单项归因.json",result)
    table("R62A_临界帧单项归因.csv",result)


def dense_checks(best,matches):
    book=sources()
    budget=Ledger("review","33节点独立复核")
    with free_roll_model():
        laws,neutral=d.setup()
        rows=[]
        log_rows=[]
        for case_index,key in enumerate(book):
            options=[item for (name,_),item in best.items() if name==key]
            if not options:
                continue
            choice=min(options,key=better)
            top=choice["topology"]
            path=matches[(key,top,choice["path_id"])]
            keep=[row for row in path if row.get("joined")]
            if len(keep)<2:
                continue
            before=np.asarray([[*r["body_pose"],r["joined_left_N"]/TOTAL] for r in keep])
            original_t=np.asarray([r["time_s"] for r in keep])
            times=np.linspace(original_t[0],original_t[-1],2*len(keep)-1)
            dense=np.array([np.interp(times,original_t,before[:,i]) for i in range(7)]).T
            left_limit=budget.maximum-budget.count
            allowance=min(40,left_limit)
            if allowance<5:
                rows.append(dict(case_id=key,status="review_budget_stop"))
                continue
            budget.select(f"{key}/{top}/dense",allowance)
            try:
                result,raw=validate(book[key],top,"dense_"+choice["path_id"],dense,laws,neutral,budget,times=times)
            except m.BudgetLimit as err:
                result=dict(status="review_limit",message=str(err))
                raw=[]
            result.update(case_id=key,topology=top,
                          conjugate_path=choice["path_id"],planned_dense_nodes=len(times),
                          coarse_terminal_left_N=choice.get("terminal_left_N"),
                          covers_17_node_horizon=len(times)==33,
                          E1_dense_pass=bool(len(times)==33 and result.get("E1_pass")))
            # A complete *prefix* at zero, if any, is reported as such, never
            # counted as verification of the reference 17-node trajectory.
            rows.append(result)
            log_rows.extend(raw)
            print("dense",key,top,result.get("joined_frames"),result.get("terminal_left_N"),result.get("fail_status"),flush=True)
        dump("R62A_加密验收.json",rows)
        table("R62A_加密逐节点.csv",log_rows)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--diagnostic-only",action="store_true")
    parser.add_argument("--dense-only",action="store_true")
    options=parser.parse_args()
    summary=log(HERE/"R62A_路径搜索实时摘要.jsonl")
    rows=log(HERE/"R62A_路径逐节点原始.jsonl")
    group={}
    for row in rows:
        group.setdefault((row["case_id"],row["topology"],row["path_id"]),[]).append(row)
    for tr in group.values():
        tr.sort(key=lambda x:x["step"])
        assert [x["step"] for x in tr]==list(range(len(tr)))
    best=selected_by_topology(summary)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Gimbal lock detected.*")
        if not options.dense_only:
            diagnostics(best,group)
        if not options.diagnostic_only:
            dense_checks(best,group)


if __name__=="__main__":
    main()