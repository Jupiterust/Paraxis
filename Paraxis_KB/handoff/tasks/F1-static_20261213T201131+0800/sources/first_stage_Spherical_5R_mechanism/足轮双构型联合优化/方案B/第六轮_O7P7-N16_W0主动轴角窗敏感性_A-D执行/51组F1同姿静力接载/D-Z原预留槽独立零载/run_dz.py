"""Run exactly one authorized D-Z IPM against the frozen independent D mechanics."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns as tick
from uuid import uuid4
import json
import os
import sys

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent
ROOT = ARCH.parent
CZ = ARCH/"C-Z固定三列同键算术补正"
SIGN = "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
LOG = HERE/"D-Z原预留槽持久流水.jsonl"
PRIOR = CZ/"C-Z固定三列持久流水.jsonl"
PRIOR_SHA = "1C463C0B625C5AB2B10051EEEFB40539995D82B4EC4857CD942B29FE14D08CC7"
KEY, SLOT = "A/F1/+16mm/W0/51", "D-Z"
MATRIX_SHA = "316A650C37C8698AD38AA1EC3E60A7CCD9F88730C92DE61747E25194D64BD4BA"
CZ_VERDICT = CZ/"C-Z固定三列_完整格力与承力验收.json"
CZ_SHA = "22E084EEF27C519DFCC680176E47AEBD82EF765CC02DC1F1BDB4F7EBE7C95E58"
AUTH = HERE/"D-Z_JP本轮授权摘录.md"
C_REVIEW = ROOT/"分析Agent1_C-Z固定三列同键算术补正_独立审核意见_v1.0.md"
C_REVIEW_SHA = "38461FC520B79B0F52CAD92B301B9EFA67771877ED5417AEA51324AAAA5A1B77"
OLD_AUTH = ROOT/"51组_F1双足定姿准静态接载_四槽JP原始执行授权登记.md"
OLD_AUTH_SHA = "AF2103B8D3B3354C1F095E2F3DC016183BD6EC48FAE6DCCAA744FD7C8AB518E3"
SEALED = ("C-P","D-P","C-49","D-49")
CLOSE = "D-Z_入口锁定.json"


def fingerprint(p):
    v = p.read_bytes()
    return dict(bytes=len(v),sha256=sha256(v).hexdigest().upper())


def read(p):
    return json.loads(p.read_bytes())


def check(p,expected):
    value = fingerprint(p)
    if value["sha256"]!=expected:
        raise ValueError(f"source fingerprint mismatch: {p}")
    return value


def history():
    prefix = PRIOR.read_bytes()
    v = LOG.read_bytes()
    assert v.startswith(prefix)
    return list(map(json.loads,v[len(prefix):].splitlines()))


def ready():
    env = os.environ
    if (env.get("P"),env.get("S"))!=("D","51") or tick()>=int(env["LIMIT_NS"]):
        raise PermissionError("live D/51 supervision required")
    start, = [r for r in history() if r["event"]=="pack_start" and r["run"]==env["R"]]
    assert start["signed"]==SIGN and start["worker"] in ("run_dz.py","deliver.py")


def log(event,**data):
    e = os.environ
    row = dict(event=event,pack=e["P"],sub=e["S"],run=e["R"],at_ns=tick(),signed=SIGN,**data)
    with LOG.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert history()[-1]==row


def save(name,data):
    p = HERE/name
    tmp = p.with_suffix(p.suffix+".writing")
    if p.exists():
        raise FileExistsError(p)
    with tmp.open("x",encoding="utf8",newline="\n") as f:
        json.dump(data,f,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist())
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(p)
    return fingerprint(p)["sha256"]


def authorize(slot):
    ready()
    if (slot!=SLOT or os.environ.get("ARMED_DZ")!=fingerprint(AUTH)["sha256"] or
            any(r["event"]=="reserve" and r.get("kind")=="LP" for r in history())):
        log("reject",key=slot,reason="slot closed or already reserved")
        raise PermissionError("only the one armed original D-Z slot is permitted")


def bind():
    expected = {
        PRIOR:PRIOR_SHA, C_REVIEW:C_REVIEW_SHA, OLD_AUTH:OLD_AUTH_SHA, CZ_VERDICT:CZ_SHA,
        ARCH/"D_同姿冻结力学矩阵.npz":MATRIX_SHA,
        CZ/"交付指纹.json":"7215EC686DF5678761608A647CF7D4235F833497CFE70972D779635E06C74739",
        ARCH/"交付指纹.json":"3379EA306EDB77ABF1065B4ED908B56E3053519DEF706EA14E081FAC244E2434"}
    evidence = {str(p):check(p,h) for p,h in expected.items()}
    for folder in (CZ,ARCH):
        for name,v in read(folder/"交付指纹.json").items():
            assert check(folder/name,v["sha256"])==v
            evidence[str(folder/name)]=v
    old_rows = list(map(json.loads,PRIOR.read_bytes().splitlines()))
    used = [r["key"] for r in old_rows if r["event"]=="reserve" and r.get("kind")=="LP"]
    assert used==["C-Z","A/F1/+16mm/W0/51"]
    c_log, = [r for r in old_rows if r["event"]=="fixed_correction_verdict"]
    c_card = read(CZ_VERDICT)
    assert c_log["evidence"]==CZ_SHA and c_log["passed"] and c_card["passed"] and c_card["physical_key"]==KEY
    assert read(CZ/"C-Z固定三列_执行账.json")["round_total"]==12525
    evidence[str(AUTH)]=fingerprint(AUTH)

    sys.path.insert(0,str(ARCH))
    import entry_lp as old
    import fixed_inputs as inputs
    import static_lp as cert
    import numpy as np
    import scipy

    archived = read(ARCH/"F1静力入口验收.json")
    assert archived["versions"]==old.versions() and archived["static_assets"]["D"]==MATRIX_SHA
    assert archived["static_assets"]["D"]!=archived["static_assets"]["C"]
    context = read(ARCH/"F1同姿质量与支承接口原量.json")
    assert context["pose_key"]==archived["pose_key"]==KEY and context["fixed_wheel_gap_lower_m"]>0.
    assert fingerprint(ARCH/"F1同姿质量与支承接口原量.json")["sha256"]==archived["fixed_pose_context"]
    src = inputs.Files()
    frozen = inputs.static_inputs(src)
    helpers = inputs.geometry_helpers(src)
    assert frozen["pose_key"]==KEY and frozen["raw_sha"]==context["D_F1_raw_sha256"]
    assert context["twelve_axis_labels"]==list(cert.AXES)
    assert max(abs(v) for v in context["twelve_axis_angles_deg"][:8])<51.
    weight,feet = old.unpack_context(context)
    model = old.model_load(archived,"D")
    assert model["mode"]=="D"
    eq = model["Aeq"]
    position = model["points"]
    selected = np.broadcast_to(np.eye(3)[:,None,:],(3,len(position),3)).reshape(3,-1)
    assert np.array_equal(eq[:3],selected)
    # Independent D matrix uses the world origin. Check the full block, not a selected cell.
    cross = np.cross(position[:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1).reshape(3,-1)
    assert np.array_equal(eq[3:],cross)
    assert np.allclose(model["b"],-np.asarray(weight["weight_world_origin"]),rtol=0.,atol=1e-13)
    lp = cert.setup(model,"Z")
    assert lp["Aeq"].shape==(6,4321) and lp["Aub"].shape==(11552,4321) and sum(lp["active"])==696
    assert np.all(lp["m"]["sides"][lp["active"]]==0)
    card = dict(physical_key=KEY,old_authorization_sha256=OLD_AUTH_SHA,auth_excerpt_sha256=evidence[str(AUTH)]["sha256"],
        C_Z_accepted_sha256=CZ_SHA,independent_D_source_sha256=MATRIX_SHA,
        D_raw_geometry_sha256=frozen["raw_sha"],wheel_gap_lower_m=context["fixed_wheel_gap_lower_m"],
        original_D_assembly=archived["coordinate_conventions"]["D"],archive_checks=archived["comparisons"],
        direct_and_bound_sources=evidence,actual_transitive_sources=src.actual,
        implementation={n:fingerprint(HERE/n) for n in ("run_dz.py","supervise.py","deliver.py")},
        scipy=scipy.__version__,numpy=np.__version__,python=sys.version)
    return card,lp,old,cert,weight,feet,helpers,c_card


def limits(lp):
    import numpy as np
    lo = np.asarray([-np.inf if a is None else a for a,b in lp["bounds"]])
    hi = np.asarray([np.inf if b is None else b for a,b in lp["bounds"]])
    return lo,hi


def archive_matrix(lp,lo,hi):
    import numpy as np
    c = lp["Aub"].tocsr()
    p = HERE/"D-Z_LP矩阵与格序.npz"
    with p.open("xb") as f:
        np.savez_compressed(f,c=lp["c"],eq=lp["Aeq"],b=lp["b"],u=lp["bub"],lower=lo,upper=hi,
             ub_values=c.data,ub_columns=c.indices,ub_rows=c.indptr,ub_shape=c.shape,side=lp["m"]["sides"],
             local=lp["m"]["local"],world=lp["m"]["points"],area=lp["m"]["area"])
        f.flush()
        os.fsync(f.fileno())
    return fingerprint(p)["sha256"]


def preflight():
    ready()
    for slot in (SLOT,*SEALED):
        try:
            authorize(slot)
        except PermissionError:
            continue
        raise AssertionError("unarmed preflight opened a physical slot")
    card,*_ = bind()
    digest=save(CLOSE,card)
    log("D_Z_preflight",evidence=digest,key=KEY)
    print("D-Z preflight verified",digest,len(card["actual_transitive_sources"]),"transitive/source entries")


def execute():
    authorize(SLOT)
    prep, = [r for r in history() if r["event"]=="D_Z_preflight"]
    assert prep["evidence"]==fingerprint(HERE/CLOSE)["sha256"]
    card,lp,old,cert,weight,feet,helpers,c_card = bind()
    assert read(HERE/CLOSE)==card
    lo,hi=limits(lp)
    matrix=archive_matrix(lp,lo,hi)
    from scipy.optimize import linprog

    authorize(SLOT)
    ident=uuid4().hex
    deadline=int(os.environ["LIMIT_NS"])
    time_limit=min(24.5,(deadline-tick())/1e9-.75)
    if time_limit<=0.:
        raise TimeoutError("no time remains in the original 25 second slot")
    log("reserve",kind="LP",key=SLOT,id=ident,physical_key=KEY,method="highs-ipm",
         authorization_sha256=OLD_AUTH_SHA,release_excerpt_sha256=card["auth_excerpt_sha256"],
         model_sha256=matrix,frozen_D_sha256=MATRIX_SHA,max_iterations=500,
         solver_time_limit_s=time_limit,deadline_ns=deadline)
    try:
        outcome=linprog(lp["c"],A_eq=lp["Aeq"],b_eq=lp["b"],A_ub=lp["Aub"],b_ub=lp["bub"],
              bounds=lp["bounds"],method="highs-ipm",
              options=dict(maxiter=500,time_limit=time_limit,primal_feasibility_tolerance=1e-9,
                           dual_feasibility_tolerance=1e-9,ipm_optimality_tolerance=1e-9))
    except BaseException as e:
        log("return",kind="LP",key=SLOT,id=ident,status=f"{type(e).__name__}: {e}")
        raise
    log("return",kind="LP",key=SLOT,id=ident,status="returned")
    raw=old.solver_card(outcome)
    digest=save("D-Z_求解原量.json",dict(raw,slot=SLOT,solve_id=ident,physical_key=KEY,matrix_sha256=matrix))
    log("D_Z_raw",id=ident,evidence=digest,success=raw["success"],status=raw["status"],iterations=raw["iterations"])
    if not outcome.success or raw["iterations"]>500 or raw["crossover_iterations"]>500:
        raise ValueError(f"D-Z HiGHS IPM stopped: {raw['message']}")
    try:
        check_vector(lp,outcome.x,lo,hi,cert,weight,feet,helpers,c_card,ident,digest,matrix,card)
    except BaseException as e:
        log("D_Z_stop",id=ident,reason=f"{type(e).__name__}: {e}")
        raise


def check_vector(lp,x,lo,hi,cert,weight,feet,helpers,c_card,ident,digest,matrix,card):
    import numpy as np
    if np.any(~np.isfinite(x)) or max(0.,max(np.r_[lo-x,x-hi]))>1e-7:
        raise ValueError("original D-Z raw variable bounds exceed signed tolerance")
    # The original D verifier runs the predefined six-column arithmetic correction at most once.
    value=cert.certify(lp,x,weight,feet,helpers)
    f=value["foot_grid_force_N"].ravel()
    corrected=np.r_[f,x[-1]]
    error=np.r_[value["component_guard_N"].ravel(),0.]
    q=lp["Aeq"]@corrected-lp["b"]
    A=lp["Aub"]
    eps=32*np.finfo(float).eps
    rows=A@corrected-lp["bub"]+(abs(A)@error+eps*(abs(A)@abs(corrected)+abs(lp["bub"])))
    edge_guard=error+eps*abs(corrected)
    fixed=(lo==0.)&(hi==0.)
    edge_guard[fixed]=0.
    edge=np.vstack((lo-corrected+edge_guard,corrected-hi+edge_guard))
    max_row=float(max(np.max(rows),0.))
    max_edge=float(max(np.max(edge),0.))
    if max(max_row,max_edge)>1e-7:
        value["issues"].append("conservative original D-Z work inequality or variable bound overflow")
    if max(abs(q[:3]))>1e-5 or max(abs(q[3:]))>1e-6:
        value["issues"].append("original six-dimensional D world-origin balance")
    assert np.all(corrected[fixed]==0.) and np.all(error[fixed]==0.)
    assert np.array_equal(corrected[2160:4320],np.zeros(2160)) and np.all(value["wheel_forces_N"]==0.)
    side,col=np.unravel_index(np.argmax(edge),edge.shape)
    delta=np.asarray(value["twelve_axis_effort_Nm"])-np.array(c_card["twelve_axis_effort_Nm"])
    elbow=np.abs(delta).max()
    value.update(passed=not value["issues"],solve_id=ident,slot=SLOT,physical_key=KEY,raw_return_sha256=digest,
          matrix_sha256=matrix,D_mechanics_source_sha256=MATRIX_SHA,corrected_full_4321=corrected,
          original_eq_residual=q,original_row_count=len(rows),max_original_work_row_excess=max_row,
          worst_work_row_0=int(np.argmax(rows)),original_variable_count=len(edge[0]),
          max_original_work_variable_excess=max_edge,worst_work_variable_0=int(col),
          worst_work_variable_bound=("lower","upper")[side],strict_zero_variable_count=int(sum(fixed)),
          wheel_gap_lower_m=card["wheel_gap_lower_m"],C_Z_torque_difference_Nm=delta,
          C_Z_max_torque_difference_Nm=elbow, C_Z_torque_comparison_used_for_D_inputs=False)
    evidence=save("D-Z_完整零载验收.json",value)
    log("D_Z_verdict",id=ident,evidence=evidence,passed=value["passed"])
    print("D-Z independent acceptance:",value["passed"],"maximum work row/bound excess",max_row,max_edge)
    if not value["passed"]:
        raise ValueError("D-Z strict check failed: "+", ".join(value["issues"]))


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="preflight":
        preflight()
    elif mode=="execute":
        execute()
    else:
        raise PermissionError("only archived preflight or original D-Z")