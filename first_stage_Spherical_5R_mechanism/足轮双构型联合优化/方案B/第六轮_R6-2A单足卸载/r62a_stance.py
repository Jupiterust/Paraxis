"""E0 root about the horizontal O–O axis and fixed-pose constraint attribution."""
from scipy import sparse
from r62a_common import *
from r62a_e0 import measurements,tightened_e0


def geometry_root(case,topology,laws,neutral,budget):
    design,sc,feet=from_case(case)
    def candidate(pitch):
        st=pose_state(design,sc,feet,[0.,0.,0.,pitch,0.,.8],topology,laws,neutral)
        if strict_geometry(st) or not tightened_e0(measurements(st)):
            raise ValueError("E0 equality or geometry")
        return st
    def balance(pitch):
        return float(d.stance_symmetric_residual(candidate(pitch))[0])
    points=[]
    for a in np.linspace(-.26,.26,9):
        try:
            points.append((a,balance(a)))
        except (ValueError,np.linalg.LinAlgError):
            points.append((a,None))
    brackets=[(a,b) for (a,x),(b,y) in zip(points,points[1:])
              if x is not None and y is not None and x*y<0.]
    brackets.sort(key=lambda ab:abs(.5*sum(ab)))
    if not brackets:
        return dict(status="no_pitch_bracket",bracket_probes=points)
    fit=budget.root(balance,brackets[0])
    st=candidate(fit.root)
    sys=base_system(st,design,targets=[(0,0,5.),(1,0,5.)])
    res=lp(sys,budget)
    values=stable_solution(sys,res)
    return dict(status="pass" if values else "force_fail",E0_pass=bool(values),
                pose=st["body"],pitch_deg=float(np.rad2deg(fit.root)),bracket_probes=points,
                solver_status=int(res.status),solver_message=str(res.message),**measurements(st),
                **pose_data(st),**(values or {}))


def only_relax(system,kind):
    shape=system["pressure_cells"]
    n=8*system["point_count"]
    if shape!=system["point_count"]:
        raise ValueError("Fixed E0 diagnostics assume only feet on the ground")
    keep=np.ones(system["ub"].shape[0],dtype=bool)
    bounds=system["bounds"].copy()
    if kind=="short_motor":
        bounds[-1]=(0.,30.47)
    elif kind=="remove_passive":
        keep[n+28:n+36]=False
    elif kind=="remove_friction":
        keep[:n]=False
    elif kind=="unlimited_pressure":
        for i in range(shape):
            bounds[3*i+2]=(0.,None)
    elif kind=="remove_cop_inset":
        keep[n+20:n+28]=False
    else:
        raise ValueError(kind)
    return dict(system,ub=system["ub"][keep],u=system["u"][keep],bounds=bounds)


def passive_deficit(system,budget):
    relaxed=only_relax(system,"remove_passive")
    H=system["ankle_rows"].reshape(4,-1)
    rhs=system["ankle_target"].ravel()
    A=sparse.vstack([relaxed["ub"],sparse.csr_matrix(np.r_[H,-H])],format="csr")
    slack=sparse.csr_matrix(np.r_[np.zeros(relaxed["ub"].shape[0]),-np.ones(8)][:,None])
    obj=np.r_[np.zeros(len(system["bounds"])),1.]
    expanded=dict(obj=obj,ub=sparse.hstack([A,slack],format="csr"),u=np.r_[relaxed["u"],rhs,-rhs],
        eq=sparse.hstack([sparse.csr_matrix(system["eq"]),sparse.csr_matrix((len(system["b"]),1))],format="csr"),
        b=system["b"],bounds=[*relaxed["bounds"],(0.,None)])
    fit=lp(expanded,budget)
    if not fit.success:
        return dict(status=int(fit.status),solver_message=str(fit.message))
    return dict(status=0,minimum_abs_peak_axis_residual_Nm=float(fit.fun),
                excess_over_axis_band_Nm=max(0.,float(fit.fun)-.020),
                signed_axis_residual_Nm=(H@fit.x[:-1]-rhs).reshape(2,2))


def attribution(case,topology,st,budget,targets):
    design,_,_=from_case(case)
    matrix=base_system(st,design,targets=targets)
    if matrix is None:
        return {"failure":"missing_pressure_model"}
    outcomes={}
    for key in ("short_motor","remove_passive","remove_friction","unlimited_pressure","remove_cop_inset"):
        model=only_relax(matrix,key)
        result=lp(model,budget)
        outcomes[key]=dict(status=int(result.status),solver_message=str(result.message))
        if result.success:
            samples=m.result_metrics(matrix,result.x)
            outcomes[key].update(peak_Nm=samples["peak_Nm"],left_N=float(samples["forces_N"][0][0][2]),
                signed_axis_Nm=samples["signed_passive_error_Nm"],max_mu_use=samples["max_friction_utilization"],
                peak_pressure_kPa=samples["peak_pressure_kPa"],CoP_world_m=samples["CoP_world_m"])
    outcomes["axis_minimax"]=passive_deficit(matrix,budget)
    return outcomes


def main():
    case_book=sources()
    e0=load(HERE/"R62A_E0验收.json")
    pitch_budget=Ledger("main","等距俯仰起姿")
    saved=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for row in e0:
            case=case_book[row["case_id"]]
            top=row["topology"]
            if case["diagnostic"] or row["geometry_status"] is not None:
                continue
            pitch_budget.select(f"{row['case_id']}/{top}/E0_on_hip_axis",
                                pitch_budget.remaining_case(row["case_id"],150))
            x=geometry_root(case,top,laws,neutral,pitch_budget)
            saved.append(dict(case_id=row["case_id"],topology=top,**x))
            print(row["case_id"],top,x.get("pitch_deg"),x["status"],x.get("peak_Nm"),flush=True)
        dump("R62A_E0对位俯仰试案.json",saved)
        table("R62A_E0对位俯仰试案.csv",saved)
        budget=Ledger("diagnostic","中立起姿归因")
        records=[]
        for row in e0:
            if row["diagnostic"] or row["geometry_status"] or row["E0_pass"]:
                continue
            case=case_book[row["case_id"]]
            top=row["topology"]
            design,sc,feet=from_case(case)
            st=pose_state(design,sc,feet,row["pose"],top,laws,neutral)
            budget.select(f"{row['case_id']}/{top}/neutral_E0",12)
            rec=attribution(case,top,st,budget,[(0,0,5.),(1,0,5.)])
            records.append(dict(case_id=row["case_id"],topology=top,variants=rec))
            print(row["case_id"],top,rec.get("axis_minimax"),flush=True)
        dump("R62A_E0单项归因.json",records)
        table("R62A_E0单项归因.csv",records)


if __name__=="__main__":
    main()