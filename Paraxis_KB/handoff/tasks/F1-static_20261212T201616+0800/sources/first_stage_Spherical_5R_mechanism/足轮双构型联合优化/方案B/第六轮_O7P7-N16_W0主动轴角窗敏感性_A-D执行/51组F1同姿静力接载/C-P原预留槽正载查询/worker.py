"""One authorized C-P DS call, using the original full P matrix."""
from pathlib import Path
from hashlib import sha256
from time import perf_counter_ns as tick,sleep
from uuid import uuid4
import json
import os
import sys

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
OLD=ARCH/"D-Z原预留槽独立零载"
DZ=ARCH/"D-Z同键零LP静力回验"
TEST=ARCH/"D-Z关闭回交方案25秒空数据复验"
AUTH=HERE/"JP本轮授权摘录.md"
REVIEW=ROOT/"分析Agent1_D-Z同键零LP静力回验_独立审核意见_v1.0.md"
CLOCK_LOG=HERE/"C-P_外层时钟.jsonl"
WORK_LOG=HERE/"C-P_调用流水.jsonl"
KEY,SLOT="A/F1/+16mm/W0/51","C-P"
C_SHA="3AF01406D0145BEE2996B068AC4597036A25A919FCF65A5E45A9AD2798DDD54B"
PIN={
    ARCH/"C_同姿冻结力学矩阵.npz":C_SHA,
    ARCH/"交付指纹.json":"3379EA306EDB77ABF1065B4ED908B56E3053519DEF706EA14E081FAC244E2434",
    OLD/"run_dz.py":"0800B06245052FA2216ED06526A13A092D7CF2885984F8C7F08199CCBD500C29",
    OLD/"D-Z原预留槽持久流水.jsonl":"29D27902D488076941B0A7B8FDE597B0092F1C7562F8D75F24F8B1DFF841DF38",
    DZ/"交付指纹.json":"FD77083BA1E207023AFF487BFB3F79A2BDF60556D0A40C592492690E2BB0B4B6",
    DZ/"D-Z静力回验_完整约束及承力验收.json":"9D2026227334657B4BC3A63A5F9E1633A88621F34DB288EFDDB1C4C585C65695",
    DZ/"D-Z零LP静力回验持久流水.jsonl":"388185CF4A94D9F40450DB583589E9CEF060C712E306F0F1B45F0600B02DBA58",
    REVIEW:"5B6157CDC5D63C7D1C13DA5BFC83896580A2CD3D41C122DDBDAFFD8C5BFA6D80",
    TEST/"交付指纹.json":"907113D7254083C0406A5D1C4BA3261495C175C2BE09BCBFD3ECD021B04A4DF3",
    TEST/"25秒空数据复验回执.json":"149B5D1BA9368566608B6B058551AF9974E74E4D726A8A3F7D19DAC615A75FF1",
    TEST/"empty_watchdog.py":"28B68F7B1D74F5AF11AE64FDB1435C96EDAD891F7AF0828BA6B8F9C955628C1C"}
SCRIPTS=("worker.py","watchdog.py","report.py")


def fp(p):
    data=p.read_bytes()
    return dict(bytes=len(data),sha256=sha256(data).hexdigest().upper())


def obj(p):
    return json.loads(p.read_bytes())


def rows(p):
    return list(map(json.loads,p.read_bytes().splitlines())) if p.exists() else []


def append(path,event,at=None,**v):
    record=dict(event=event,monotonic_ns=tick() if at is None else at,**v)
    with path.open("a",encoding="utf-8",newline="\n") as f:
        f.write(json.dumps(record,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert rows(path)[-1]==record


def save(name,value):
    p=HERE/name
    stage=p.with_suffix(p.suffix+".writing")
    if p.exists():
        raise FileExistsError(p)
    # Materialize before opening the destination. No auxiliary native objects enter the raw return.
    image=json.dumps(value,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist())+"\n"
    with stage.open("x",encoding="utf-8",newline="\n") as f:
        f.write(image)
        f.flush()
        os.fsync(f.fileno())
    stage.replace(p)
    return fp(p)["sha256"]


def sources():
    marked={str(p):fp(p) for p in PIN}
    for path,sha in PIN.items():
        assert marked[str(path)]["sha256"]==sha,path
    for folder in (ARCH,DZ,TEST):
        for name,card in obj(folder/"交付指纹.json").items():
            p=folder/name
            assert fp(p)==card,p
            marked[str(p)]=card
    marked[str(AUTH)]=fp(AUTH)
    return marked


def bind():
    marks=sources()
    verdict=obj(DZ/"D-Z静力回验_完整约束及承力验收.json")
    run=obj(DZ/"D-Z静力回验_执行账.json")
    assert verdict["physical_key"]==KEY and verdict["passed"] and run["passed"] and run["round_total"]==12527
    assert run["new_LP"]==0 and verdict["right_zero_cells"]==720
    timer=obj(TEST/"25秒空数据复验回执.json")
    assert timer["passed"] and timer["deadline_s"]==25 and timer["lead_s"]==2
    assert timer["full_tree_exit_confirmed_ns"]<=timer["original_deadline_ns"]
    prior=rows(OLD/"D-Z原预留槽持久流水.jsonl")
    C51=sum(r["duration_ns"] for r in prior if r["event"]=="pack_end" and (r["pack"],r["sub"])==("C","51"))
    assert C51==50_512_855_900 and 900-C51/1e9>25.
    assert not any(r["event"]=="reserve" and r.get("key") in ("C-P","D-P") for r in prior)

    sys.path[:0]=[str(OLD),str(ARCH)]
    import run_dz as dd
    import numpy as np
    import entry_lp as old_entry
    import static_lp as cert
    from scipy.sparse import csr_matrix

    source,_,_,_,weight,feet,helpers,c_card=dd.bind()
    assert source["physical_key"]==KEY and c_card["passed"] and c_card["physical_key"]==KEY
    first=obj(ARCH/"F1静力入口验收.json")
    assert first["static_assets"]["C"]==C_SHA and first["pose_key"]==KEY
    model=old_entry.model_load(first,"C")
    lp=cert.setup(model,"P")
    lo,hi=dd.limits(lp)
    assert lp["Aeq"].shape==(6,4321) and lp["Aub"].shape==(11553,4321) and sum(lp["active"])==1392
    original_base=ARCH/"C-Z_LP矩阵与格序.npz"
    with np.load(original_base,allow_pickle=False) as z:
        for n,k in (("eq","Aeq"),("b","b")):
            assert np.array_equal(z[n],lp[k])
        for k,n in (("sides","side"),("local","local"),("points","world"),("area","area")):
            assert np.array_equal(model[k],z[n])
        ub=csr_matrix((z["ub_values"],z["ub_columns"],z["ub_rows"]),shape=tuple(z["ub_shape"]))
        assert (lp["Aub"][:-1]-ub).nnz==0 and np.array_equal(lp["bub"][:-1],z["u"])
    assert np.array_equal(lp["Aub"][-1].toarray()[0],lp["query"])
    assert np.array_equal(lp["c"],-lp["query"]) and np.count_nonzero(lp["query"])==720
    assert lp["bub"][-1]==1.-cert.QUERY_INSET
    card=dict(physical_key=KEY,authorization=fp(AUTH),slot=SLOT,model_C_sha256=C_SHA,
         evidence=source,accepted_D_Z_sha256=PIN[DZ/"D-Z静力回验_完整约束及承力验收.json"],
         old_C_Z_work_sha256=fp(original_base)["sha256"],query_N=1.,query_existing_inward_reservation_N=cert.QUERY_INSET,
         original_C51_used_s=C51/1e9,source_fingerprints=marks,
         script_fingerprints={name:fp(HERE/name) for name in SCRIPTS})
    return card,lp,lo,hi,old_entry,cert,weight,feet,helpers


def preflight():
    assert not os.environ.get("PARAXIS_CP_RUN")
    card,*_=bind()
    save("C-P_入口核验.json",card)
    print("C-P read-only preflight verified both accepted zero-load witnesses and archived C work matrix")


def arm():
    run=os.environ["PARAXIS_CP_RUN"]
    save("工作进程就绪.json",dict(run=run,pid=os.getpid()))
    until=tick()+8_000_000_000
    path=HERE/"实案监督放行.json"
    while tick()<until:
        if path.exists():
            a=obj(path)
            if a["run"]==run and a["pid"]==os.getpid() and a["slot"]==SLOT:
                return a
            raise PermissionError("unexpected supervisor gate")
        sleep(.01)
    raise PermissionError("required 25s process-tree supervision missing")


def archive_matrix(lp,lo,hi):
    import numpy as np
    a=lp["Aub"].tocsr()
    path=HERE/"C-P_原矩阵与格序.npz"
    with path.open("xb") as f:
        np.savez_compressed(f,c=lp["c"],eq=lp["Aeq"],b=lp["b"],u=lp["bub"],lower=lo,upper=hi,
             ub_values=a.data,ub_columns=a.indices,ub_rows=a.indptr,ub_shape=a.shape,
             side=lp["m"]["sides"],local=lp["m"]["local"],area=lp["m"]["area"],world=lp["m"]["points"])
        f.flush()
        os.fsync(f.fileno())
    return fp(path)["sha256"]


def execute():
    monitor=arm()
    data,lp,lo,hi,old_entry,cert,weight,feet,helpers=bind()
    assert data==obj(HERE/"C-P_入口核验.json")
    assert monitor["authorization_sha256"]==fp(AUTH)["sha256"]
    assert monitor["deadline_ns"]-monitor["start_ns"]==25_000_000_000
    if any(r["event"]=="reserve" for r in rows(WORK_LOG)):
        raise PermissionError("C-P single call already reserved")
    matrix=archive_matrix(lp,lo,hi)
    from scipy.optimize import linprog
    time_limit=(monitor["request_at_ns"]-tick())/1e9-.6
    if time_limit<=0:
        raise TimeoutError("C-P call deadline spent before reserve")
    ident=uuid4().hex
    append(WORK_LOG,"reserve",id=ident,run=monitor["run"],key=SLOT,physical_key=KEY,
           matrix_sha256=matrix,method="highs-ds",maxiter=500,solver_time_limit_s=time_limit,
           deadline_ns=monitor["deadline_ns"],nominal_right_normal_cap_N=1.)
    try:
        outcome=linprog(lp["c"],A_eq=lp["Aeq"],b_eq=lp["b"],A_ub=lp["Aub"],b_ub=lp["bub"],
             bounds=lp["bounds"],method="highs-ds",
             options=dict(maxiter=500,time_limit=time_limit,disp=True,primal_feasibility_tolerance=1e-9,
                          dual_feasibility_tolerance=1e-9,ipm_optimality_tolerance=1e-9))
    except BaseException as e:
        append(WORK_LOG,"return",id=ident,key=SLOT,status=f"{type(e).__name__}: {e}")
        raise
    append(WORK_LOG,"return",id=ident,key=SLOT,status="returned")
    raw=old_entry.solver_card(outcome)
    save_raw=save("C-P_求解原量.json",dict(raw,physical_key=KEY,call_id=ident,matrix_sha256=matrix))
    append(WORK_LOG,"solver_raw",id=ident,evidence=save_raw,status=raw["status"],
           iterations=raw["iterations"],has_vector=outcome.x is not None)
    if not outcome.success or outcome.x is None or raw["iterations"]>500 or raw["crossover_iterations"]>500:
        append(WORK_LOG,"stop",id=ident,reason="original solver eligibility/iteration gate",detail=raw["message"])
        raise ValueError(raw["message"])
    try:
        certify(lp,outcome.x,lo,hi,cert,weight,feet,helpers,ident,save_raw,matrix)
    except BaseException as e:
        append(WORK_LOG,"stop",id=ident,reason=f"{type(e).__name__}: {e}")
        raise


def certify(lp,x,lo,hi,cert,weight,feet,helpers,ident,raw,matrix):
    import numpy as np
    assert np.isfinite(x).all() and max(0.,max(np.r_[lo-x,x-hi]))<=1e-7
    real_correct=cert.correct
    used=0
    data={}
    def once(p,v):
        nonlocal used
        if used:
            raise PermissionError("more than one arithmetic correction")
        used=1
        append(WORK_LOG,"arithmetic_reserve",id=ident,count=1)
        f,err,info=real_correct(p,v)
        data.update(corrected=np.r_[f,x[-1]],error=np.r_[err,0.],correction=info)
        saved=save("C-P_补正向量与误差.json",dict(data,call_id=ident,matrix_sha256=matrix,raw_sha256=raw))
        append(WORK_LOG,"arithmetic_return",id=ident,evidence=saved)
        return f,err,info
    cert.correct=once
    try:
        result=cert.certify(lp,x,weight,feet,helpers)
    finally:
        cert.correct=real_correct
    vector,error=data["corrected"],data["error"]
    A=lp["Aub"]
    rhs=lp["bub"]
    eps=32*np.finfo(float).eps
    row=A@vector-rhs
    guard=abs(A)@error+eps*(abs(A)@abs(vector)+abs(rhs))
    fixed=(lo==0.)&(hi==0.)
    bound_guard=error+eps*abs(vector)
    bound_guard[fixed]=0.
    lo_slack=vector-lo-bound_guard
    hi_slack=hi-vector-bound_guard
    row_max=float(max(0.,max(row+guard)))
    edge_max=float(max(0.,max(-lo_slack),max(-hi_slack)))
    residual=lp["Aeq"]@vector-lp["b"]
    if max(row_max,edge_max)>1e-7:
        result["issues"].append("original propagated work inequalities or variable bounds")
    if max(abs(residual[:3]))>1e-5 or max(abs(residual[3:]))>1e-6:
        result["issues"].append("original six-dimensional C balance")
    assert np.all(vector[fixed]==0.) and np.all(error[fixed]==0.) and np.all(result["wheel_forces_N"]==0.)
    right=result["normal"][1]
    passed=not result["issues"]
    result.update(passed=passed,physical_key=KEY,call_id=ident,original_raw_sha256=raw,
        work_matrix_sha256=matrix,original_balance_residual=residual,work_inequalities=len(row),work_variable_count=len(vector),
        max_work_row_excess=row_max,max_work_bound_excess=edge_max,
        worst_work_row_0=int(np.argmax(row+guard)),strict_zero_variable_count=int(sum(fixed)),
        right_load_proved_positive=passed and right["lower_N"]>0.,
        right_at_least_1_N=passed and right["lower_N"]>=1.)
    audit=HERE/"C-P_逐项约束误差.npz"
    with audit.open("xb") as f:
        np.savez_compressed(f,work_row_residual=row,work_row_guard=guard,guarded_work_row=row+guard,
            work_lower_slack=lo_slack,work_upper_slack=hi_slack,work_variable_guard=bound_guard,
            original_eq_residual=residual,material_cell_force=result["foot_grid_force_N"],
            material_cell_error=result["component_guard_N"])
        f.flush()
        os.fsync(f.fileno())
    result["full_error_audit_sha256"]=fp(audit)["sha256"]
    digest=save("C-P_完整正载验收.json",result)
    append(WORK_LOG,"verdict",id=ident,evidence=digest,passed=passed,
           right_normal_lower_N=right["lower_N"],right_positive=result["right_load_proved_positive"])
    print("C-P validation",passed,"right lower N",right["lower_N"],"issues",result["issues"])
    if not passed:
        raise ValueError("original C-P constraints failed")


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="preflight":
        preflight()
    elif mode=="execute":
        execute()
    else:
        raise PermissionError("original C-P slot only")