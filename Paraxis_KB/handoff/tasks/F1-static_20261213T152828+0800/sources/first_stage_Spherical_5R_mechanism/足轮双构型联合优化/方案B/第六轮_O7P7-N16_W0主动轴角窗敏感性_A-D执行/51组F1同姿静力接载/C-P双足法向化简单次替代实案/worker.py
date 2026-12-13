"""Run the one released C-P normal-model DS slot."""
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
from math import fsum
from pathlib import Path
from time import perf_counter_ns as tick,sleep
from uuid import uuid4
import json
import os
import sys

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
ORIG=ARCH/"C-P原预留槽正载查询"
METHOD=ARCH/"双足法向载荷转移零LP推导与合成验收"
NORMAL=ARCH/"C-Z法向化简补正验收"
TEST=ARCH/"D-Z关闭回交方案25秒空数据复验"
REVIEW=ROOT/"分析Agent1_双足法向转移零LP推导及合成验收_独立审核意见_v1.0.md"
AUTH=HERE/"JP本轮授权摘录.md"
CLOCK_LOG=HERE/"替代C-P_外层时钟.jsonl"
WORK_LOG=HERE/"替代C-P_调用流水.jsonl"
KEY="A/F1/+16mm/W0/51"
SLOT="C-P-replacement-normal"
ORIGINAL_MATRIX=ORIG/"C-P_原矩阵与格序.npz"
PIN={
    ORIGINAL_MATRIX:"6992D66F6C98CAB91630B81E3AC8073C63B1B10A83264BA8F56F883D9CDAE915",
    ORIG/"交付指纹.json":"527D7FE3F5459F9EC30DA40970C8A637C0C14F366374B386F08C956F5EF7B486",
    ORIG/"worker.py":"7B849BBC4C35DC268490885626DE7D3602DEF24254D838404FE6112FF0649CAD",
    METHOD/"交付指纹.json":"EAD608451B4F7E3E0571B7E9F10AF8A245CD7292F763998E36F1F4F0C17D12FF",
    METHOD/"F1原矩阵只读推导.json":"CA68538ED5E03516804E4F63C606C4E624A869C9E4B3F0BEAD91A36BB59C2CAB",
    METHOD/"双足法向化简合成验收.json":"1BAE0B88D3D2D8B798FDA377CDD6C2DE6F13FAB7FC53CE25D6324F61E66071A1",
    METHOD/"transfer_model.py":"8C497638BC591CB6406EAC29541DA2DB950E8A85B0F4C669F5BA4973D2E2F68F",
    NORMAL/"交付指纹.json":"181A95ECA1A9871AAD1FC297C9C094001F775C1F2FD398D057FFF1102318F980",
    NORMAL/"normal_cz.py":"090ACD9AF9CDF773137BB0BFF458508E91E052A1061674C67C5D619AB12E867C",
    NORMAL/"static_lp_candidate.py":"BA36A69BB0B6E3DC0078E75321DDD45407207518394CE93B200FC8D365FD005E",
    REVIEW:"4AB8A218979351F12B7184A04C98C104C2BB41739000E0A1E0F8C05EB18C81BD",
    TEST/"empty_watchdog.py":"28B68F7B1D74F5AF11AE64FDB1435C96EDAD891F7AF0828BA6B8F9C955628C1C"}


def fp(p):
    b=p.read_bytes()
    return dict(bytes=len(b),sha256=sha256(b).hexdigest().upper())


def obj(p):
    return json.loads(p.read_bytes())


def rows(p):
    return list(map(json.loads,p.read_bytes().splitlines())) if p.exists() else []


def append(path,event,at=None,**fields):
    record=dict(event=event,monotonic_ns=tick() if at is None else at,**fields)
    with path.open("a",encoding="utf-8",newline="\n") as f:
        f.write(json.dumps(record,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert rows(path)[-1]==record


def save(name,data):
    path=HERE/name
    stage=path.with_suffix(path.suffix+".writing")
    if path.exists():
        raise FileExistsError(path)
    text=json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.tolist())+"\n"
    with stage.open("x",encoding="utf-8",newline="\n") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    stage.replace(path)
    return fp(path)["sha256"]


def sources():
    marks={str(p):fp(p) for p in PIN}
    assert all(marks[str(p)]["sha256"]==h for p,h in PIN.items())
    for folder in (ORIG,METHOD,NORMAL):
        for name,value in obj(folder/"交付指纹.json").items():
            p=folder/name
            assert fp(p)==value,p
            marks[str(p)]=value
    marks[str(AUTH)]=fp(AUTH)
    return marks


def bind():
    marks=sources()
    original=obj(ORIG/"C-P_调用账.json")
    evidence=obj(METHOD/"F1原矩阵只读推导.json")
    sims=obj(METHOD/"双足法向化简合成验收.json")
    assert original["total"]==evidence["round_total"]==12528 and original["used"]==1
    assert original["solver_iterations"]==500 and not original["has_raw_vector"]
    assert evidence["physical_key"]==original["physical_key"]==KEY and evidence["new_F1_vectors"]==0
    assert evidence["reverse_equivalence_proved"] is False and sims["synthetic_only"]
    assert sims["cases"]["normal_signed_redistribution"]["accepted"]
    for path,expected in evidence["source_fingerprints"].items():
        assert fp(Path(path))==expected,path

    spec=spec_from_file_location("frozen_C_P_entry",ORIG/"worker.py")
    old_cp=module_from_spec(spec)
    spec.loader.exec_module(old_cp)
    original_binding,lp,lo,hi,old_entry,original_certificate,weight,feet,helpers=old_cp.bind()

    import numpy as np
    from scipy.sparse import csr_matrix
    sys.path[:0]=[str(METHOD),str(NORMAL)]
    import transfer_model as model
    import normal_cz as arithmetic
    import static_lp_candidate as contacts
    assert Path(model.__file__).resolve()==METHOD/"transfer_model.py"
    assert Path(arithmetic.__file__).resolve()==NORMAL/"normal_cz.py"
    assert Path(contacts.__file__).resolve()==NORMAL/"static_lp_candidate.py"

    with np.load(ORIGINAL_MATRIX,allow_pickle=False) as fixed:
        for k,n in (("Aeq","eq"),("b","b"),("c","c"),("bub","u")):
            assert np.array_equal(lp[k],fixed[n]),k
        assert np.array_equal(fixed["lower"],lo) and np.array_equal(fixed["upper"],hi)
        for field,n in (("sides","side"),("local","local"),("points","world"),("area","area")):
            assert np.array_equal(lp["m"][field],fixed[n]),field
        archive=csr_matrix((fixed["ub_values"],fixed["ub_columns"],fixed["ub_rows"]),shape=tuple(fixed["ub_shape"]))
        assert (lp["Aub"]-archive).nnz==0
    red=model.select(lp["Aeq"],lp["b"],lp["Aub"],lp["bub"],lp["c"],lo,hi,
                      lp["m"]["sides"],lp["m"]["area"],lp["m"]["points"])
    assert np.array_equal(red.columns,evidence["retained_normal_columns"])
    assert np.array_equal(red.retained_rows,evidence["retained_original_inequality_rows"])
    assert np.array_equal(red.dropped_rows,evidence["automatic_original_inequality_rows"])
    assert red.eq.shape==(3,1393) and red.ub.shape==(33,1393)
    assert red.ub_rhs[-1]==float(evidence["working_right_query_upper_N"])
    ident=dict(physical_key=KEY,slot=SLOT,replaces=original["reserved"][0]["id"],
               original_work_matrix_sha256=PIN[ORIGINAL_MATRIX],reduced_columns=red.columns,
               original_retained_rows=red.retained_rows,nominal_query_N=1.,working_query_upper_N=red.ub_rhs[-1],
               source_fingerprints=marks,original_physical_binding=original_binding,
               script_fingerprints={n:fp(HERE/n) for n in ("worker.py","watchdog.py","report.py")})
    return ident,red,lp,lo,hi,old_entry,contacts,arithmetic,model,weight,feet,helpers


def preflight():
    if os.environ.get("PARAXIS_CP_RED_RUN"):
        raise PermissionError("read-only preflight")
    card,*_=bind()
    save("替代C-P_入口核验.json",card)
    print("Read-only preflight passed; original C-P byte identity and approved 1393 columns verified")


def arm():
    run=os.environ["PARAXIS_CP_RED_RUN"]
    save("工作进程就绪.json",dict(run=run,pid=os.getpid()))
    until=tick()+8_000_000_000
    p=HERE/"实案监督放行.json"
    while tick()<until:
        if p.exists():
            a=obj(p)
            if a["run"]==run and a["pid"]==os.getpid() and a["slot"]==SLOT:
                return a
            raise PermissionError("watchdog gate mismatch")
        sleep(.01)
    raise PermissionError("approved outer monitor missing")


def npz(name,**arrays):
    import numpy as np
    path=HERE/name
    with path.open("xb") as f:
        np.savez_compressed(f,**arrays)
        f.flush()
        os.fsync(f.fileno())
    return fp(path)["sha256"]


def execute():
    monitor=arm()
    card,red,lp,lo,hi,old_entry,contacts,arithmetic,model,weight,feet,helpers=bind()
    assert card["script_fingerprints"]==obj(HERE/"替代C-P_入口核验.json")["script_fingerprints"]
    assert save_card(card)==obj(HERE/"替代C-P_入口核验.json")
    assert monitor["authorization_sha256"]==fp(AUTH)["sha256"]
    assert monitor["deadline_ns"]-monitor["start_ns"]==25_000_000_000
    if any(r["event"]=="reserve" for r in rows(WORK_LOG)):
        raise PermissionError("replacement C-P was already used")
    a=red.ub.tocsr()
    digest=npz("替代C-P_1393维冻结矩阵.npz",c=red.c,eq=red.eq,b=red.rhs,u=red.ub_rhs,lo=red.lower,hi=red.upper,
           ub_values=a.data,ub_columns=a.indices,ub_rows=a.indptr,ub_shape=a.shape,
           original_columns=red.columns,retained_original_rows=red.retained_rows)
    from scipy.optimize import linprog
    time_limit=(monitor["request_at_ns"]-tick())/1e9-.6
    if time_limit<=0.:
        raise TimeoutError("no time remains before the authorized call")
    ident=uuid4().hex
    append(WORK_LOG,"reserve",id=ident,run=monitor["run"],key=SLOT,physical_key=KEY,replaces=card["replaces"],
           original_work_matrix_sha256=PIN[ORIGINAL_MATRIX],reduced_matrix_sha256=digest,method="highs-ds",
           maxiter=500,solver_time_limit_s=time_limit,deadline_ns=monitor["deadline_ns"],nominal_query_N=1.)
    try:
        outcome=linprog(red.c,A_eq=red.eq,b_eq=red.rhs,A_ub=red.ub,b_ub=red.ub_rhs,
              bounds=list(zip(red.lower,red.upper)),method="highs-ds",
              options=dict(maxiter=500,time_limit=time_limit,disp=True,
                           primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
    except BaseException as e:
        append(WORK_LOG,"return",id=ident,key=SLOT,status=f"{type(e).__name__}: {e}")
        raise
    append(WORK_LOG,"return",id=ident,key=SLOT,status="returned")
    raw=old_entry.solver_card(outcome)
    raw_sha=save("替代C-P_求解原量.json",dict(raw,id=ident,physical_key=KEY,reduced_matrix_sha256=digest))
    append(WORK_LOG,"solver_raw",id=ident,evidence=raw_sha,status=raw["status"],iterations=raw["iterations"],
           has_vector=outcome.x is not None)
    if not outcome.success or outcome.x is None or raw["iterations"]>500 or raw["crossover_iterations"]>500:
        append(WORK_LOG,"stop",id=ident,reason="HiGHS result outside approved status/iterations",detail=raw["message"])
        raise ValueError(raw["message"])
    try:
        certify(red,lp,lo,hi,outcome.x,contacts,arithmetic,model,weight,feet,helpers,ident,raw_sha)
    except BaseException as e:
        append(WORK_LOG,"stop",id=ident,reason=f"{type(e).__name__}: {e}")
        raise


def save_card(value):
    # Canonical comparison of the exact persisted fingerprint/mapping payload.
    return json.loads(json.dumps(value,allow_nan=False,default=lambda v:v.tolist()))


def certify(red,lp,lo,hi,y,contacts,arithmetic,model,weight,feet,helpers,ident,raw_sha):
    import numpy as np
    assert y.shape==(1393,) and np.isfinite(y).all()
    vector=np.zeros(4321)
    vector[red.columns]=y
    assert np.array_equal(vector[red.columns],y) and np.all(vector[:-1].reshape(-1,3)[:,:2]==0.)
    f_sha=save("替代C-P_原格序未校正向量.json",dict(full_4321=vector,id=ident,physical_key=KEY,raw_sha256=raw_sha))
    append(WORK_LOG,"embedded",id=ident,evidence=f_sha)
    arithmetic.original_check(lp,vector,(lo,hi))
    method=arithmetic.correction_factory(contacts)
    one=[]
    def once(problem,before):
        if one:
            raise PermissionError("correction already reserved")
        one.append(True)
        append(WORK_LOG,"arithmetic_reserve",id=ident,count=1)
        f,e,info=method(problem,before)
        assert all(k<2160 for k in info["columns"])
        update=np.r_[f,vector[-1]]
        band=np.r_[e,0.]
        saved=save("替代C-P_补正向量与误差.json",dict(id=ident,full_4321=update,component_guard=band,
                  correction=info,full_raw_sha256=f_sha))
        append(WORK_LOG,"arithmetic_return",id=ident,evidence=saved)
        return f,e,info
    contact=contacts.certify_contacts(lp,vector,weight,correction_fn=once)
    assert len(one)==1
    out=np.r_[contact["foot_grid_force_N"].ravel(),vector[-1]]
    err=np.r_[contact["component_guard_N"].ravel(),0.]
    assert np.all(out[:-1].reshape(-1,3)[:,:2]==0.) and np.all(contact["wheel_forces_N"]==0.)
    right0=fsum(vector[2162:4320:3])
    assert right0==contact["normal"][1]["nominal_N"]
    official=model.full_checks(lp,out,lo,hi,err)
    if not official["accepted"]:
        contact["issues"].append("conservative original work rows, bounds or equilibrium")
    result=contacts.certify_ports(lp,contact,weight,feet,helpers)
    passed=not result["issues"]
    right=result["normal"][1]
    material=lp["m"]
    A=lp["Aub"]
    b=lp["bub"]
    eps=32*np.finfo(float).eps
    row=A@out-b
    rg=abs(A)@err+eps*(abs(A)@abs(out)+abs(b))
    bg=err+eps*abs(out)
    strict=(lo==0.)&(hi==0.)
    bg[strict]=0.
    L=out-lo-bg
    U=hi-out-bg
    assert max(0.,max(row+rg))==official["guarded_inequality_excess"]
    assert max(0.,max(-L),max(-U))==official["guarded_variable_excess"]
    audit=npz("替代C-P_原矩阵逐项误差.npz",work_row_nominal=row,work_row_guard=rg,
         work_row_guarded_excess=row+rg,work_lower_guarded_slack=L,work_upper_guarded_slack=U,
         work_bound_guard=bg,original_eq_residual=official["eq_residual"],cell_area_m2=material["area"],
         cells_force=result["foot_grid_force_N"],cells_force_error=result["component_guard_N"])
    result.update(passed=passed,id=ident,physical_key=KEY,retains_original_full_work=True,work_check=official,
          right_load_proved_positive=passed and right["lower_N"]>0.,
          at_least_1_N=passed and right["lower_N"]>=1.0,raw_1393_sha256=raw_sha,
          original_full_4321_raw_sha256=f_sha,original_work_matrix_sha256=PIN[ORIGINAL_MATRIX],
          detailed_error_audit_sha256=audit,worst_work_row_0=int(np.argmax(row+rg)),
          worst_lower_column_0=int(np.argmin(L)),worst_upper_column_0=int(np.argmin(U)),
          strict_zero_variable_count=int(sum(strict)))
    saved=save("替代C-P_完整正载验收.json",result)
    append(WORK_LOG,"verdict",id=ident,evidence=saved,passed=passed,right_normal=result["normal"][1],
           positive_pass=result["right_load_proved_positive"])
    print("C-P corrected certificate",passed,"right:",right,"issues:",result["issues"],flush=True)
    if not passed:
        raise ValueError("full original strict certificate rejected")


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="preflight":
        preflight()
    elif mode=="execute":
        execute()
    else:
        raise PermissionError("single C-P replacement only")