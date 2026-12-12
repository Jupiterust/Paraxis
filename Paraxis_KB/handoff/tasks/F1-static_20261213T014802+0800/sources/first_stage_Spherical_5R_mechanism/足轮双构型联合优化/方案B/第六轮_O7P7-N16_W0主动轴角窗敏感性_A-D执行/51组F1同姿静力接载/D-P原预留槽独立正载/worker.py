"""Original D-P slot with an explicit no-crossover gate."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns as tick, sleep
from uuid import uuid4
import inspect
import json
import os
import sys
import warnings

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
OLD=ARCH/"D-Z原预留槽独立零载"
TEST=ARCH/"D-Z关闭回交方案25秒空数据复验"
DIAG=ARCH/"D-Z回交硬限只读诊断"
AUTH=HERE/"JP本轮授权摘录.md"
REVIEW=ROOT/"分析Agent1_D-Z关闭回交方案25秒空数据复验_独立审核意见_v1.0.md"
KEY="A/F1/+16mm/W0/51"
SLOT="D-P"
CLOCK_LOG=HERE/"D-P_外层时钟.jsonl"
WORK_LOG=HERE/"D-P_调用流水.jsonl"
ARCHIVED_MATRIX=OLD/"D-Z_LP矩阵与格序.npz"
FROZEN_D_SHA="316A650C37C8698AD38AA1EC3E60A7CCD9F88730C92DE61747E25194D64BD4BA"
OLD_MATRIX_SHA="EBA93C5C50DF7D451B6E81FB48296B16E74E83CB469830120289832183358828"
CP=ARCH/"C-P固定比例0p4单次定姿回验"
DZ=ARCH/"D-Z同键零LP静力回验"
PATCH=ARCH/"D-Z零LP归档补正与证据复核"
CP_REVIEW=ROOT/"分析Agent1_C-P固定比例0p4单次定姿回验_独立审核意见_v1.0.md"
SOURCE={
    CP/"交付指纹.json":"1112AA89532F29FD8BB88DC303AF641BA813BD1CE5CDAE05E553E9490929EED0",
    CP/"C-P定姿回验_完整约束及接口.json":"831A04BFB82A3BDC5A7A2C89DD970E7626F102ED24FB7C825215286A9477763B",
    CP_REVIEW:"72B43D689136635DFD1550359A8D9F15D8E14E7A03D95B18D9573C280947466E",
    DZ/"交付指纹.json":"FD77083BA1E207023AFF487BFB3F79A2BDF60556D0A40C592492690E2BB0B4B6",
    DZ/"D-Z静力回验_完整约束及承力验收.json":"9D2026227334657B4BC3A63A5F9E1633A88621F34DB288EFDDB1C4C585C65695",
    PATCH/"archive_patch.py":"463937B4F24C004BE0085CC3F5BCF95E0370CB539423E57808CA2CE1C02E0F1C",
    ARCHIVED_MATRIX:OLD_MATRIX_SHA,
    OLD/"交付指纹.json":"E75D66D2E40C905F5335CF446D5C12BDE669E05883137688E582649317187DCE",
    OLD/"D-Z原预留槽持久流水.jsonl":"29D27902D488076941B0A7B8FDE597B0092F1C7562F8D75F24F8B1DFF841DF38",
    OLD/"run_dz.py":"0800B06245052FA2216ED06526A13A092D7CF2885984F8C7F08199CCBD500C29",
    TEST/"交付指纹.json":"907113D7254083C0406A5D1C4BA3261495C175C2BE09BCBFD3ECD021B04A4DF3",
    TEST/"25秒空数据复验回执.json":"149B5D1BA9368566608B6B058551AF9974E74E4D726A8A3F7D19DAC615A75FF1",
    TEST/"empty_watchdog.py":"28B68F7B1D74F5AF11AE64FDB1435C96EDAD891F7AF0828BA6B8F9C955628C1C",
    REVIEW:"61BC034A0CD46901C4CF2D67C021CA0CE0A83FFF9AB7EFEE1BE1D8B56642F3A6",
    DIAG/"交付指纹.json":"5423213318B3F6BA9A3D462839A2B8EB504896890A33096BBFA124EDC0CC79E0"}
SCRIPTS=("worker.py","watchdog.py","report.py")


def fp(p):
    b=p.read_bytes()
    return dict(bytes=len(b),sha256=sha256(b).hexdigest().upper())


def obj(p):
    return json.loads(p.read_bytes())


def rows(p):
    return list(map(json.loads,p.read_bytes().splitlines())) if p.exists() else []


def append(path,event,at=None,**v):
    row=dict(event=event,monotonic_ns=tick() if at is None else at,**v)
    with path.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert rows(path)[-1]==row


def save(name,v):
    p=HERE/name
    tmp=p.with_suffix(p.suffix+".writing")
    if p.exists():
        raise FileExistsError(p)
    encoded=json.dumps(v,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist())+"\n"
    with tmp.open("x",encoding="utf8",newline="\n") as f:
        f.write(encoded)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(p)
    return fp(p)["sha256"]


def sources():
    fingerprints={str(p):fp(p) for p in SOURCE}
    for p,h in SOURCE.items():
        assert fingerprints[str(p)]["sha256"]==h,p
    for folder in (OLD,TEST,DIAG,CP,DZ):
        for name,wanted in obj(folder/"交付指纹.json").items():
            path=folder/name
            actual=fp(path)
            assert actual==wanted,path
            fingerprints[str(path)]=actual
    fingerprints[str(AUTH)]=fp(AUTH)
    return fingerprints


def bind():
    chain=sources()
    timer=obj(TEST/"25秒空数据复验回执.json")
    assert timer["passed"] and timer["deadline_s"]==25. and timer["lead_s"]==2.
    assert timer["full_tree_exit_confirmed_ns"]<=timer["original_deadline_ns"]
    previous=obj(OLD/"D-Z_调用账.json")
    assert previous["round_total"]==12526 and previous["used"]==1 and not previous["strict_witness_acquired"]
    assert previous["iteration_gate"]["crossover"]==1186
    cp=obj(CP/"C-P定姿回验_完整约束及接口.json")
    cp_bill=obj(CP/"C-P定姿回验_执行账.json")
    dz=obj(DZ/"D-Z静力回验_完整约束及承力验收.json")
    assert cp["physical_key"]==dz["physical_key"]==KEY and cp["passed"] and dz["passed"]
    assert cp_bill["cumulative"]==12529 and cp_bill["new_LP"]==0 and cp["right_positive_main_witness"]
    assert cp["right_normal_conservative_interval_N"][0]>0.
    prior,=previous["booked_slots"]
    assert prior["physical_key"]==KEY and prior["frozen_D_sha256"]==FROZEN_D_SHA

    sys.path.insert(0,str(OLD))
    import run_dz as independent
    import numpy as np
    import scipy
    from scipy import sparse
    from scipy.optimize import _linprog_highs
    from scipy.optimize._highspy import _core,_highs_wrapper

    evidence,zero,old_entry,cert,weight,feet,helpers,_=independent.bind()
    assert evidence["physical_key"]==KEY and evidence["independent_D_source_sha256"]==FROZEN_D_SHA
    zero_lo,zero_hi=independent.limits(zero)
    lp=cert.setup(zero["m"],"P")
    lo,hi=independent.limits(lp)
    assert zero["m"]["mode"]=="D" and lp["Aeq"].shape==(6,4321)
    assert lp["Aub"].shape==(11553,4321) and sum(lp["active"])==1392
    assert lp["bub"][-1]==1.-cert.QUERY_INSET
    expected_query=np.zeros(4321)
    expected_query[2162:4320:3]=1.
    assert np.array_equal(lp["query"],expected_query)
    assert np.array_equal(lp["c"],-expected_query)
    assert np.array_equal(lp["Aub"][-1].toarray().ravel(),expected_query)
    assert np.array_equal(lo[:2160],zero_lo[:2160]) and np.array_equal(hi[:2160],zero_hi[:2160])
    with np.load(ARCHIVED_MATRIX,allow_pickle=False) as fixed:
        for k,n in (("Aeq","eq"),("b","b"),("bub","u"),("c","c")):
            assert np.array_equal(zero[k],fixed[n]),k
        assert np.array_equal(zero_lo,fixed["lower"]) and np.array_equal(zero_hi,fixed["upper"])
        m=lp["m"]
        for k,n in (("sides","side"),("local","local"),("points","world"),("area","area")):
            assert np.array_equal(m[k],fixed[n]),k
        ub=sparse.csr_matrix((fixed["ub_values"],fixed["ub_columns"],fixed["ub_rows"]),shape=tuple(fixed["ub_shape"]))
        assert (zero["Aub"]-ub).nnz==0 and (lp["Aub"][:-1]-ub).nnz==0
        assert np.array_equal(lp["Aeq"],fixed["eq"]) and np.array_equal(lp["b"],fixed["b"])
        assert np.array_equal(lp["bub"][:-1],fixed["u"])
    h=_core._Highs()
    assert h.setOptionValue("run_crossover","off")==_core.HighsStatus.kOk
    assert h.getOptionValue("run_crossover")==(_core.HighsStatus.kOk,"off")
    runtime={"scipy":scipy.__version__,"highs":h.version(),
             "scipy_linprog_ipm_source":fp(Path(inspect.getfile(_linprog_highs))),
             "scipy_highs_wrapper":fp(Path(inspect.getfile(_highs_wrapper))),
             "native_core":fp(Path(_core.__file__))}
    synth=obj(DIAG/"原生HiGHS合成结果.json")
    assert synth["native_off_verified"] and runtime["highs"]==synth["runtime"]["highs"]
    for name,value in runtime.items():
        other=synth["runtime"][name]
        if isinstance(value,dict):
            assert value=={k:other[k] for k in ("bytes","sha256")}
        else:
            assert value==other
    # Validate the actual installed enum serializer and missing-field rejection
    # on synthetic metadata only. The essential return never contains options.
    sys.path.insert(0,str(PATCH))
    import archive_patch
    assert Path(archive_patch.__file__).resolve()==PATCH/"archive_patch.py"
    encoded=json.loads(json.dumps({"sense":_core.ObjSense.kMinimize},default=archive_patch.encode_aux))
    assert encoded["sense"]=={"enum_type":"ObjSense","name":"kMinimize","value":1}
    fixture={"success":True,"status":0,"x":[0.]}
    assert archive_patch.assess_counts(fixture,{"crossover_nit":0},dict(ipm_nit=14,simplex_nit=0,crossover_nit=0))["passed"]
    assert not archive_patch.assess_counts(fixture,{},dict(ipm_nit=14,simplex_nit=0,crossover_nit=0))["passed"]
    card=dict(scope="one original D-P slot, crossover off",physical_key=KEY,sources=chain,runtime=runtime,
         independent_archive=evidence,bound_C_P=SOURCE[CP/"C-P定姿回验_完整约束及接口.json"],
         bound_D_Z=SOURCE[DZ/"D-Z静力回验_完整约束及承力验收.json"],D_Z_matrix_sha256=OLD_MATRIX_SHA,
         query=dict(nominal_cap_N=1.,working_cap_N=float(lp["bub"][-1])),
         archival_preflight={"ObjSense":encoded["sense"],"missing_counters_rejected":True},
         previous_D_Z_result_preserved=True,round_before=12529,
         method="highs-ipm",run_crossover="off",max_ipm_iterations=500,clock_limit_s=25.0,clock_trigger_s=23.0,
         script_fingerprints={name:fp(HERE/name) for name in SCRIPTS})
    return card,lp,lo,hi,old_entry,cert,weight,feet,helpers,cp


def preflight():
    if os.environ.get("PARAXIS_DP_RUN"):
        raise PermissionError("preflight is read-only")
    card,*_=bind()
    save("D-P_入口核验.json",card)
    print("Preflight verified frozen D matrix and unchanged HiGHS binary; native crossover option reads off")


def arm():
    run=os.environ["PARAXIS_DP_RUN"]
    save("工作进程就绪.json",dict(run=run,pid=os.getpid()))
    stop=tick()+8_000_000_000
    while tick()<stop:
        p=HERE/"实案监督放行.json"
        if p.exists():
            try:
                armed=obj(p)
            except json.JSONDecodeError:
                armed=None
            if armed:
                if armed["pid"]==os.getpid() and armed["run"]==run and armed["slot"]==SLOT:
                    return armed
                raise PermissionError("mismatched watch authorization")
        sleep(.01)
    raise PermissionError("no monitored authorization")


def execute():
    armed=arm()
    card,lp,lo,hi,old_entry,cert,weight,feet,helpers,c_card=bind()
    assert obj(HERE/"D-P_入口核验.json")==card
    assert armed["authorization_sha256"]==fp(AUTH)["sha256"] and armed["deadline_ns"]-armed["start_ns"]==25_000_000_000
    assert armed["deadline_ns"]-armed["request_at_ns"]==2_000_000_000
    matrix=archive_matrix(lp,lo,hi)
    if any(r["event"]=="reserve" for r in rows(WORK_LOG)):
        raise PermissionError("the single actual replacement LP is already reserved")

    from scipy.optimize import linprog,_linprog_highs,OptimizeWarning
    from archive_patch import assess_counts,encode_aux
    calls=[]
    original=_linprog_highs._highs_wrapper
    def tapped(*args,**kwargs):
        if calls:
            raise PermissionError("native wrapper entered twice")
        options=args[-1] if args else kwargs["options"]
        assert options["run_crossover"]=="off" and options["ipm_iteration_limit"]==500 and options["solver"]=="ipm"
        record=dict(options=dict(options),fields={})
        calls.append(record)
        r=original(*args,**kwargs)
        record["fields"]={name:(None if r.get(name) is None else int(r[name]))
                          for name in ("ipm_nit","simplex_nit","crossover_nit")}
        return r
    _linprog_highs._highs_wrapper=tapped
    solver_limit=(armed["request_at_ns"]-tick())/1e9-.6
    if solver_limit<=0.:
        raise TimeoutError("available LP time consumed by archive verification")
    ident=uuid4().hex
    append(WORK_LOG,"reserve",run=armed["run"],key=SLOT,id=ident,physical_key=KEY,
           matrix_sha256=matrix,independent_D_sha256=FROZEN_D_SHA,method="highs-ipm",
           run_crossover="off",max_ipm_iterations=500,solver_time_limit_s=solver_limit,
           request_at_ns=armed["request_at_ns"],deadline_ns=armed["deadline_ns"])
    try:
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always",OptimizeWarning)
            r=linprog(lp["c"],A_eq=lp["Aeq"],b_eq=lp["b"],A_ub=lp["Aub"],b_ub=lp["bub"],
                      bounds=lp["bounds"],method="highs-ipm",
                      options=dict(run_crossover="off",maxiter=500,time_limit=solver_limit,disp=True,
                                   primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,
                                   ipm_optimality_tolerance=1e-9))
    except BaseException as ex:
        append(WORK_LOG,"return",key=SLOT,id=ident,status=f"{type(ex).__name__}: {ex}")
        raise
    finally:
        _linprog_highs._highs_wrapper=original
    append(WORK_LOG,"return",key=SLOT,id=ident,status="returned")
    called,=calls
    warnings_text=[str(w.message) for w in captured]
    raw=old_entry.solver_card(r)
    native=called["fields"]
    explicit_front=None if r.get("crossover_nit") is None else int(r["crossover_nit"])
    essential=assess_counts(raw,{"crossover_nit":explicit_front},native)
    raw_digest=save("D-P_求解原量.json",dict(raw,call_id=ident,physical_key=KEY,
                 D_matrix_sha256=matrix,archived_physical_mechanics_sha256=FROZEN_D_SHA,
                 explicit_frontend_crossover_nit=explicit_front,native_counters=native,strict_solver_gate=essential))
    append(WORK_LOG,"raw_return",id=ident,evidence=raw_digest,strict_solver_gate=essential,
           native_fields=native,status=raw["status"])
    # Optional options are archived after the complete original return and counters.
    options=json.loads(json.dumps(called["options"],default=encode_aux,allow_nan=False))
    save("D-P_原生配置.json",dict(options=options,scipy_warnings=warnings_text,call_id=ident))
    if not essential["passed"]:
        append(WORK_LOG,"stop",id=ident,reason="solver/iteration/no-crossover gate",
               detail=essential["failures"])
        raise ValueError("HiGHS result outside the authorized optimal IPM-only gate")
    try:
        finish_certificate(lp,r.x,lo,hi,cert,weight,feet,helpers,c_card,ident,raw_digest,card,matrix)
    except BaseException as ex:
        append(WORK_LOG,"certificate_stop",id=ident,reason=f"{type(ex).__name__}: {ex}")
        raise


def archive_matrix(lp,lo,hi):
    import numpy as np
    a=lp["Aub"].tocsr()
    p=HERE/"D-P_原矩阵与格序.npz"
    with p.open("xb") as f:
        np.savez_compressed(f,c=lp["c"],eq=lp["Aeq"],b=lp["b"],u=lp["bub"],lower=lo,upper=hi,
             ub_values=a.data,ub_columns=a.indices,ub_rows=a.indptr,ub_shape=a.shape,
             side=lp["m"]["sides"],local=lp["m"]["local"],area=lp["m"]["area"],world=lp["m"]["points"])
        f.flush()
        os.fsync(f.fileno())
    return fp(p)["sha256"]


def finish_certificate(lp,x,lo,hi,cert,weight,feet,helpers,c_card,ident,source_raw,card,matrix):
    import numpy as np
    if np.any(~np.isfinite(x)) or max(0.,max(np.r_[lo-x,x-hi]))>1e-7:
        raise ValueError("original D-P raw variable bounds exceed signed tolerance")
    original_correct=cert.correct
    correction_count=0
    def once(problem,raw):
        nonlocal correction_count
        if correction_count:
            raise PermissionError("at most one original arithmetic correction")
        correction_count=1
        append(WORK_LOG,"arithmetic_reserve",id=ident,attempts=1)
        force,error,info=original_correct(problem,raw)
        digest=save("D-P_补正向量与误差.json",dict(call_id=ident,source_raw_sha256=source_raw,
            full_4321=np.r_[force,x[-1]],component_error_4321=np.r_[error,0.],correction=info,
            D_matrix_sha256=matrix))
        append(WORK_LOG,"arithmetic_return",id=ident,evidence=digest)
        return force,error,info
    cert.correct=once
    try:
        result=cert.certify(lp,x,weight,feet,helpers)
    finally:
        cert.correct=original_correct
    assert correction_count==1
    corrected=np.r_[result["foot_grid_force_N"].ravel(),x[-1]]
    error=np.r_[result["component_guard_N"].ravel(),0.]
    eq=lp["Aeq"]@corrected-lp["b"]
    A=lp["Aub"]
    eps=32*np.finfo(float).eps
    r=A@corrected-lp["bub"]+(abs(A)@error+eps*(abs(A)@abs(corrected)+abs(lp["bub"])))
    edge_guard=error+eps*abs(corrected)
    fixed=(lo==0.)&(hi==0.)
    edge_guard[fixed]=0.
    edges=np.vstack((lo-corrected+edge_guard,corrected-hi+edge_guard))
    row_excess=float(max(0.,max(r)))
    edge_excess=float(max(0.,max(edges.ravel())))
    if max(row_excess,edge_excess)>1e-7:
        result["issues"].append("conservative original D-P work inequality or variable bound overflow")
    if max(abs(eq[:3]))>1e-5 or max(abs(eq[3:]))>1e-6:
        result["issues"].append("original six-dimensional D world-origin balance")
    assert np.all(corrected[fixed]==0.) and np.all(error[fixed]==0.)
    assert np.all(result["wheel_forces_N"]==0.)
    right=result["normal"][1]
    interval=[float(np.nextafter(right["lower_N"],-np.inf)),float(np.nextafter(right["upper_N"],np.inf))]
    if not 0.<interval[0]<=interval[1]<=1.:
        result["issues"].append("right-foot bounded query lacks a strict positive lower bound")
    audit=HERE/"D-P_全部工作行与边界误差.npz"
    with audit.open("xb") as f:
        np.savez_compressed(f,row_excess_with_guard=r,
            row_nominal=A@corrected-lp["bub"],row_guard=abs(A)@error+eps*(abs(A)@abs(corrected)+abs(lp["bub"])),
            lower_excess_with_guard=edges[0],upper_excess_with_guard=edges[1],variable_guard=edge_guard,
            exact_zero_mask=fixed,physical_grid_area=lp["m"]["area"],physical_grid_sides=lp["m"]["sides"])
        f.flush()
        os.fsync(f.fileno())
    assert len(r)==11553 and len(corrected)==4321
    diff=np.asarray(result["twelve_axis_effort_Nm"])-np.array(c_card["twelve_axis_effort_Nm"])
    result.update(passed=not result["issues"],call_id=ident,physical_key=KEY,raw_return_sha256=source_raw,
         D_P_work_matrix_sha256=matrix,archived_D_Z_work_matrix_sha256=OLD_MATRIX_SHA,corrected_full_4321=corrected,
         original_eq_residual=eq,original_row_count=len(r),max_original_work_row_excess=row_excess,
         original_variable_count=len(corrected),max_original_work_variable_excess=edge_excess,
         strict_zero_variable_count=int(sum(fixed)),C_P_torque_difference_Nm=diff,
         C_P_max_torque_difference_Nm=float(max(abs(diff))),
         right_normal_conservative_interval_N=interval,
         right_positive=not result["issues"] and interval[0]>0.,
         at_least_1_N=not result["issues"] and interval[0]>=1.,
         work_constraint_error_sha256=fp(audit)["sha256"],
         C_P_right_normal_conservative_interval_N=c_card["right_normal_conservative_interval_N"],
         worst_original_work_row_0=int(np.argmax(r)),
         worst_original_work_bound_column_0=int(np.argmax(np.max(edges,axis=0))),
         wheel_gap_lower_m=card["independent_archive"]["wheel_gap_lower_m"])
    sha=save("D-P_完整正载验收.json",result)
    append(WORK_LOG,"verdict",id=ident,evidence=sha,passed=result["passed"])
    print("Strict D-P candidate acceptance:",result["passed"], result["issues"],flush=True)
    if not result["passed"]:
        raise ValueError("return failed the original D-P certificate")


if __name__=="__main__":
    flag,=sys.argv[1:]
    if flag=="preflight":
        preflight()
    elif flag=="execute":
        execute()
    else:
        raise PermissionError("only preflight or single released D-P IPM")