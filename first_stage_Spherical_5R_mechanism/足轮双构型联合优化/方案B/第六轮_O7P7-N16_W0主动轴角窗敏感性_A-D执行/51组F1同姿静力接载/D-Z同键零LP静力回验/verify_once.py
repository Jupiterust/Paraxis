"""One archive-bound D-Z certificate using the original fixed-order correction."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns as tick
from uuid import uuid4
import csv
import json
import os
import sys

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
OLD=ARCH/"D-Z原预留槽独立零载"
REPLACE=ARCH/"D-Z关闭回交单次替代实案"
PROOF=ARCH/"D-Z零LP归档补正与证据复核"
REVIEW=ROOT/"分析Agent1_D-Z零LP归档补正与等价运行证据_独立审核意见_v1.0.md"
RECOVERY=REPLACE/"替代D-Z_求解原量_恢复前缀.json"
TEMP_RAW=REPLACE/"替代D-Z_求解原量.json.writing"
MATRIX=OLD/"D-Z_LP矩阵与格序.npz"
KEY="A/F1/+16mm/W0/51"
CALL="27643955d6b2462e88dd8eceb1a643ee"
TAPE=HERE/"D-Z零LP静力回验持久流水.jsonl"
HASHES={
    RECOVERY:"17A671A0F0F97517B465759FA1E9A2F676DA345CF1AE65E7F1CBF3D78031F151",
    TEMP_RAW:"64E11E7A0F969D900DE59047C75FC5B62359FCC1BFDD7C7D7C92BFEAA278886E",
    MATRIX:"EBA93C5C50DF7D451B6E81FB48296B16E74E83CB469830120289832183358828",
    ARCH/"D_同姿冻结力学矩阵.npz":"316A650C37C8698AD38AA1EC3E60A7CCD9F88730C92DE61747E25194D64BD4BA",
    OLD/"run_dz.py":"0800B06245052FA2216ED06526A13A092D7CF2885984F8C7F08199CCBD500C29",
    OLD/"交付指纹.json":"E75D66D2E40C905F5335CF446D5C12BDE669E05883137688E582649317187DCE",
    REPLACE/"交付指纹.json":"1CF74B491726A56DE7456D78E897AAD19CF41E7DA233BF6B0F70826EFAF1926B",
    PROOF/"交付指纹.json":"610BC7BB935AA3EA719F3F7A15968692E0A22638AE1F7CBC94EE8228FD7FBDDB",
    PROOF/"原档证据及计数字段裁定.json":"E9DA87D2F049342D8AECF4CD25091B1CF289670309E50BC82CA9A0D27D0EF67D",
    REVIEW:"50008EF3515B82C9C8463C82B33F81FB8952CE69D7CA01C7F093946AB670E456"}
F_TOL=1e-5
M_TOL=1e-6
WORK_TOL=1e-7


def fp(p):
    data=p.read_bytes()
    return dict(bytes=len(data),sha256=sha256(data).hexdigest().upper())


def read(p):
    return json.loads(p.read_bytes())


def rows(p=TAPE):
    return [json.loads(r) for r in p.read_bytes().splitlines()] if p.exists() else []


def event(name,**kwargs):
    row=dict(event=name,monotonic_ns=tick(),physical_key=KEY,archived_call_id=CALL,**kwargs)
    with TAPE.open("a",encoding="utf-8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert rows()[-1]==row


def save(name,data):
    path=HERE/name
    if path.exists():
        raise FileExistsError(path)
    stage=path.with_suffix(path.suffix+".writing")
    with stage.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(data,f,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist())
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    stage.replace(path)
    return fp(path)["sha256"]


def bound_sources():
    marks={str(p):fp(p) for p in HASHES}
    assert all(marks[str(p)]["sha256"]==h for p,h in HASHES.items())
    for folder in (OLD,REPLACE,PROOF):
        for key,val in read(folder/"交付指纹.json").items():
            p=folder/key
            assert fp(p)==val,p
            marks[str(p)]=val
    mark=HERE/"JP本轮授权摘录.md"
    marks[str(mark)]=fp(mark)
    return marks


def bind():
    marks=bound_sources()
    state=read(PROOF/"原档证据及计数字段裁定.json")
    assert state["physical_key"]==KEY and state["call_id"]==CALL and state["round_total"]==12527
    assert state["recovered_vector_bitwise_match"]
    assert all(value is None for value in state["archived_raw_fields"].values())
    assert state["provenance_assessment"]["zero_crossover"]["equivalent_run_evidence"]
    assert state["provenance_assessment"]["pure_ipm"]["equivalent_run_evidence"]
    recovery=read(RECOVERY)
    raw=recovery["SciPy_return_prefix"]
    prefix,rest=TEMP_RAW.read_text(encoding="utf-8").split(',\n  "native_options_and_counters": ',1)
    assert json.loads(prefix+"\n}")==raw and raw["success"] and raw["status"]==0
    assert state["matrix_sha256"]==raw["D_matrix_sha256"]==HASHES[MATRIX]
    assert raw["call_id"]==CALL and raw["physical_key"]==KEY
    assert recovery["partial_raw_fingerprint"]==marks[str(TEMP_RAW)]
    assert not recovery["original_constraints_certificate_started"]

    sys.path.insert(0,str(OLD))
    import run_dz as old
    import numpy as np
    from scipy.sparse import csr_matrix

    original,lp,_,cert,weight,feet,helpers,c_card=old.bind()
    assert original["physical_key"]==KEY and original["independent_D_source_sha256"]==HASHES[ARCH/"D_同姿冻结力学矩阵.npz"]
    lo,hi=old.limits(lp)
    with np.load(MATRIX,allow_pickle=False) as frozen:
        for model,saved in (("Aeq","eq"),("b","b"),("bub","u"),("c","c")):
            assert np.array_equal(lp[model],frozen[saved]),model
        assert np.array_equal(lo,frozen["lower"]) and np.array_equal(hi,frozen["upper"])
        for model,saved in (("sides","side"),("local","local"),("points","world"),("area","area")):
            assert np.array_equal(lp["m"][model],frozen[saved]),model
        A=csr_matrix((frozen["ub_values"],frozen["ub_columns"],frozen["ub_rows"]),shape=tuple(frozen["ub_shape"]))
        assert (lp["Aub"]-A).nnz==0
    x=np.asarray(raw["x"],dtype=float)
    assert x.shape==(4321,) and np.isfinite(x).all()
    x.flags.writeable=False
    record=dict(physical_key=KEY,archived_call_id=CALL,source_fingerprints=marks,
         original_D_binding=original,archived_raw_fields=state["archived_raw_fields"],
         equivalent_evidence_accepted_per_independent_review_sha256=HASHES[REVIEW],
         original_Z_constraints=dict(work_inequalities=11552,variables=4321),
         code={name:fp(HERE/name) for name in ("verify_once.py","close_review.py")},LP=0)
    return record,x,lp,lo,hi,cert,weight,feet,helpers,c_card


def preflight():
    assert not rows()
    data,*_=bind()
    digest=save("D-Z静力回验_入口核验.json",data)
    event("preflight",evidence=digest)
    print("Frozen input and independent D working matrix verified")


def once():
    import numpy as np
    prior=rows()
    assert len(prior)==1 and prior[0]["event"]=="preflight"
    assert prior[0]["evidence"]==fp(HERE/"D-Z静力回验_入口核验.json")["sha256"]
    evidence,x,lp,lo,hi,cert,weight,feet,helpers,c_card=bind()
    assert evidence==read(HERE/"D-Z静力回验_入口核验.json")
    ident=uuid4().hex
    # Exclusive marker remains even on termination. An execution or correction cannot be repeated.
    save("D-Z静力回验_一次执行预占.json",dict(id=ident,LP=0,requested_max_correction=1,
         archive_d_vector_sha256=HASHES[RECOVERY],work_matrix_sha256=HASHES[MATRIX]))
    event("static_review_reserve",id=ident,LP=0)

    original_correct=cert.correct
    used=0
    update={}
    def one_correct(p,v):
        nonlocal used
        if used:
            raise PermissionError("original correction already attempted")
        used=1
        event("arithmetic_reserve",id=ident,count=1,LP=0)
        assert p is lp and np.array_equal(v.view(np.uint64),x.view(np.uint64))
        force,band,record=original_correct(p,v)
        out=np.r_[force,x[-1]]
        error=np.r_[band,0.]
        move=out-x
        idx=np.asarray(record["columns"])
        other=~np.isin(np.arange(4321),idx)
        assert np.array_equal(out[other].view(np.uint64),x[other].view(np.uint64)) and np.all(error[other]==0.)
        update.update(full_4321=out,component_error_4321=error,correction=record)
        saved=save("D-Z静力回验_补正向量与误差.json",dict(update,physical_key=KEY,
            archived_call_id=CALL,review_id=ident,input_sha256=HASHES[RECOVERY],matrix_sha256=HASHES[MATRIX],
            stored_delta_at_correction_columns_N=move[idx]))
        event("arithmetic_return",id=ident,evidence=saved)
        return force,band,record

    cert.correct=one_correct
    try:
        # The unmodified archived D-Z certificate reads original ports, pressure, friction,
        # capacity and CoP. Only its single correction is wrapped for evidence capture.
        if max(0.,max(np.r_[lo-x,x-hi]))>WORK_TOL:
            raise ValueError("raw D-Z work bounds outside original tolerance")
        result=cert.certify(lp,x,weight,feet,helpers)
        assert used==1
        close_checks(ident,result,update,x,lp,lo,hi,cert,c_card)
    except BaseException as error:
        event("stop",id=ident,reason=f"{type(error).__name__}: {error}",arithmetic_attempts=used)
        raise
    finally:
        cert.correct=original_correct


def close_checks(ident,result,update,x,lp,lo,hi,cert,c_card):
    import numpy as np
    out=update["full_4321"]
    error=update["component_error_4321"]
    assert np.array_equal(out[:-1],result["foot_grid_force_N"].ravel())
    assert np.array_equal(error[:-1],result["component_guard_N"].ravel())
    eps=32*np.finfo(float).eps
    A, rhs=lp["Aub"],lp["bub"]
    nominal=A@out-rhs
    guard=abs(A)@error+eps*(abs(A)@abs(out)+abs(rhs))
    all_rows=nominal+guard
    lower_slack=out-lo
    upper_slack=hi-out
    fixed=(lo==0.)&(hi==0.)
    bracket=error+eps*abs(out)
    bracket[fixed]=0.
    low=lower_slack-bracket
    high=upper_slack-bracket
    row_excess=float(max(0.,max(all_rows)))
    var_excess=float(max(0.,max(-low),max(-high)))
    eq=lp["Aeq"]@out-lp["b"]
    eq_limits=[F_TOL]*3+[M_TOL]*3
    finite_balance=bool(np.all(abs(eq)<=eq_limits))
    right_force=out[2160:4320].reshape(720,3)
    zeros=bool(np.all(right_force==0.) and np.all(out[fixed]==0.) and np.all(error[fixed]==0.))
    wheel_zero=bool(np.all(np.asarray(result["wheel_forces_N"])==0.))
    checks=dict(work_inequalities=row_excess<=WORK_TOL,all_variable_bounds=var_excess<=WORK_TOL,
          nominal_original_balance=finite_balance,all_right_720_cells_and_original_strict_zeros=zeros,wheels_zero=wheel_zero,
          original_contact_capacity_ports=bool(result["passed"]))
    if not all(checks.values()):
        result["issues"].extend(name for name,valid in checks.items() if not valid)
    rows_out=zip(range(len(nominal)),nominal,guard,all_rows,all_rows<=WORK_TOL)
    csv_out("D-Z静力回验_11552条工作不等式.csv",
            ("row_0","nominal_LHS_minus_RHS","propagated_guard","guarded_excess","within_original_tol"),rows_out)
    vars_out=zip(range(len(out)),lo,hi,x,out,error,bracket,lower_slack,upper_slack,low,high,fixed,
                 np.maximum(-low,-high)<=WORK_TOL)
    csv_out("D-Z静力回验_4321个变量边界.csv",
            ("column_0","work_lower","work_upper","archived","after_correction","component_error","work_guard",
             "nominal_lower_slack","nominal_upper_slack","guarded_lower_slack","guarded_upper_slack","strict_zero","pass"),vars_out)
    make_contact_csv(lp,result,cert,eps)
    diff=np.asarray(result["twelve_axis_effort_Nm"])-np.asarray(c_card["twelve_axis_effort_Nm"])
    result.update(passed=all(checks.values()),checks=checks,physical_key=KEY,archived_call_id=CALL,
          review_id=ident,original_vector_sha256=HASHES[RECOVERY],work_matrix_sha256=HASHES[MATRIX],
          original_equilibrium_residual=eq,equilibrium_component_tolerance=eq_limits,
          correction_rhs_error_bound=update["correction"]["source_and_roundoff_rhs_bound"],
          work_inequalities_checked=len(nominal),variable_bounds_checked=len(out),strict_zero_variables=int(sum(fixed)),
          right_zero_cells=len(right_force),work_tol=WORK_TOL,work_max_row_excess=row_excess,
          work_max_variable_excess=var_excess,worst_row_0=int(np.argmax(all_rows)),
          worst_lower_column_0=int(np.argmin(low)),worst_upper_column_0=int(np.argmin(high)),
          C_Z_same_frame_torque_delta_Nm=diff,LP=0,round_total=12527)
    saved=save("D-Z静力回验_完整约束及承力验收.json",result)
    event("verdict",id=ident,evidence=saved,passed=result["passed"])
    print("D-Z strict review:",result["passed"],"max row and bound excess:",row_excess,var_excess,flush=True)
    if not result["passed"]:
        raise ValueError("original tolerance check did not pass")


def make_contact_csv(lp,result,cert,eps):
    import numpy as np
    m=lp["m"]
    force=result["foot_grid_force_N"]
    e=result["component_guard_N"]
    fz=force[:,2]
    cap=lp["pressure"]
    n=force.shape[0]
    pressure=np.divide(fz,m["area"]*1000,out=np.zeros(n),where=m["area"]>0)
    slack=cap-fz-e[:,2]-eps*(abs(fz)+cap)
    slack[~lp["active"]]=0.
    cones=force[:,:2]@cert.DIR.T-cert.BETA*fz[:,None]
    guard=e[:,:2]@abs(cert.DIR.T)+cert.BETA*e[:,2,None]+eps*(
          abs(force[:,:2])@abs(cert.DIR.T)+cert.BETA*abs(fz)[:,None])
    normal=fz-e[:,2]-eps*abs(fz)
    grid=zip(range(n),m["sides"],m["area"],force[:,0],force[:,1],fz,
             e[:,0],e[:,1],e[:,2],pressure,slack,normal,np.min(-cones-guard,axis=1))
    csv_out("D-Z静力回验_逐格接触力与压力摩擦.csv",
            ("grid_0","physical_side_0_left_1_right","area_m2","Fx_N","Fy_N","Fz_N","Fx_error_N","Fy_error_N",
             "Fz_error_N","pressure_kPa","pressure_slack_N","lower_normal_N","min_friction_halfplane_slack_N"),grid)


def csv_out(name,headers,data):
    with (HERE/name).open("x",encoding="utf-8-sig",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(headers)
        writer.writerows(data)


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="preflight":
        preflight()
    elif mode=="execute":
        once()
    else:
        raise PermissionError("zero-LP static review only")