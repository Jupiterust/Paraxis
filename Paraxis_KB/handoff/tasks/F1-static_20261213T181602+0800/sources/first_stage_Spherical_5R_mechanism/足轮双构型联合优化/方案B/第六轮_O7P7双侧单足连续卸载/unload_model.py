"""Frozen O7P7 model, finite contact and audited solve entry points."""
from collections import Counter
from itertools import product
from pathlib import Path
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PRIOR = BASE / "第六轮_OC_PE收尾扩展与足踝最低力矩"
TASKS = BASE / "第六轮_任务书待联合审核"
TASK = TASKS / "Paraxis_O7P7双侧单足连续卸载及足踝沿途需求专项_正式任务书_v1.0_待三方签批.md"
SIGN = TASKS / "Paraxis_O7P7双侧单足连续卸载及足踝沿途需求专项_v1.0_三方签批记录.md"
PROOFS = PRIOR / "左右四工况独立压力虚功复核.json"
STANDS = PRIOR / "800毫米中立与质量.jsonl"
DIAG = PRIOR / "临界容量与正腿矩裕量复核.json"
sys.path.insert(0, str(PRIOR))
import tail_core as t

c, n, s = t.c, t.n, t.s
CAP, TOTAL = t.CAP, t.TOTAL
PITCH = 16.
OLD = 10039
LIMIT = dict(A=80, B=480, C=300, diagnostic=140)
SIDES = ("R", "L")
CELLS = len(n.m.mask_grid("original")[0])
MIRROR = c.BODY_MIRROR
NGRID = 2 * CELLS
POSE_STEPS = (17, 33)
PAIR_NEAR_DEG = .5
PAIR_EXACT_DEG = 1.e-6
PAIR_LOAD_DIFF_N = 10.
# Dimensionless progress. Nominal branches preserve two flat world foot frames.
VOLUMES = dict(position_m=5.e-5, force_N=1.e-5, moment_Nm=1.e-6, lp=1.e-7)
C_MOTOR_PERM = c.MOTOR_PERM
D = n.m


def read(p):
    return n.read_json(p if isinstance(p, Path) else HERE / p)


def dump(name, payload):
    n.dump(HERE / name, payload)


def stream(name, payload):
    n.stream(HERE / name, payload)


def rows(name):
    return n.readl(HERE / name)


def ledger():
    return [dict(log=file.name, **record)
            for file in sorted(HERE.glob("调用_*.jsonl"))
            for record in n.readl(file)]


class Budget:
    def __init__(self, package, stage):
        self.package = package
        self.label = f"调用_{package}_{stage}.jsonl"
        if (HERE / self.label).exists():
            raise FileExistsError(self.label)
        prior = ledger()
        self.start = len(prior)
        self.limit = min(LIMIT[package] - sum(x["package"] == package for x in prior),
                         1000 - self.start, 24000 - OLD - self.start)
        self.count = 0

    def run(self, category, label, solver, *args, **kwargs):
        if self.count >= self.limit:
            raise RuntimeError(f"authorized {self.package} budget exhausted")
        self.count += 1
        key = dict(package=self.package, call=self.count, method=category, label=label, time=n.time_stamp())
        stream(self.label, dict(record="started", **key))
        status = "exception"
        try:
            result = solver(*args, **kwargs)
            status = int(result.status)
            return result
        finally:
            stream(self.label.replace("调用_", "返回_", 1), dict(record="returned", status=status, **key))

    def lp(self, label, system, method="highs-ds"):
        return self.run(method, label, linprog, system["obj"], bounds=system["bounds"],
                        A_eq=system["eq"], b_eq=system["b"], A_ub=system["ub"], b_ub=system["u"],
                        method=method, options=dict(time_limit=14., primal_feasibility_tolerance=1.e-9,
                                                    dual_feasibility_tolerance=1.e-9))


def setup():
    cfg = next(x for x in read(PRIOR / "执行登记与输入指纹.json")["geometries"] if x["id"] == "O7P7")
    assert np.allclose([cfg["independent_mm"][k] for k in ("OC", "OD", "CP", "PE", "DP")],
                       [381.29542519976195, 150., 200.54955038444356, 333.3082165154095, 418.5042041589329],
                       atol=1.e-9, rtol=0.)
    return cfg, c.case_setup(cfg)


def stand():
    return next(x["result"] for x in n.readl(STANDS) if x["id"] == "O7P7")


def archived():
    return {(x["side"], x["event"]): x for x in read(PROOFS)
            if x["id"] == "O7P7" and x["kind"] == "16" and x["passed"]}


def register():
    sha = n.digest(TASK)
    assert sha == "64fbae7b9738483afbaf6205d00ea3b4edbcb5fd051c237ef0d7b72095fcfcea"
    assert sha.upper() in SIGN.read_text(encoding="utf-8-sig") and "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    book = read(PRIOR / "验收与追溯.json")
    manifest = PRIOR / "结项文件_SHA256.json"
    assert book["cumulative"] == OLD and len(n.readl(PRIOR / "合并调用账.jsonl")) == 245
    hashes = read(manifest)
    assert all(n.digest(PRIOR / k) == value for k, value in hashes.items())
    sources = [TASK, SIGN, manifest, PROOFS, STANDS, DIAG, PRIOR / "执行登记与输入指纹.json",
               PRIOR / "验收与追溯.json", PRIOR / "合并调用账.jsonl", PRIOR / "专项联合结项归档记录.md",
               c.HERE / "CAD电机中心映射.json", c.SOURCE_GEO, Path(t.__file__),
               *[Path(mod.__file__) for mod in (c, n, s, n.d, D, D.geo, D.ankle)]]
    cfg, _ = setup()
    archive = archived()
    dump("执行登记与输入指纹.json", dict(
        time=n.time_stamp(), budgets=LIMIT, prior_calls=OLD, geometry=cfg, old_hash_entries=len(hashes),
        sources={p.as_posix(): n.digest(p) for p in sources},
        E0=stand()["geometry"]["body_pose"], endpoints={f"{a}/{b}": q["pose"] for (a,b),q in archive.items()},
        B_seeds=["same smooth interpolation E0 to archived ground", "same linear and staged-height variants",
                 "bounded repair with equal trial opportunities; mirror only as seed"],
        attempted_paths_per_side=6, nonlinear_maxiter=55, posture_bounds=s.BOUNDS,
        contact="80 kPa, 0.45 inscribed octagon, 5 mm pressure cells and 5 mm CoP inset at each load-bearing foot",
        tolerances=VOLUMES, pair_tolerances=dict(both_near_deg=PAIR_NEAR_DEG,
              exact_deg=PAIR_EXACT_DEG, min_load_difference_N=PAIR_LOAD_DIFF_N),
        first_pass="17 nodes per side, same geometry rules and solver limits; 33 grid preserves 17 nodes",
        interpolation="body path from seeded knots; fixed sole frames before terminal. Cell forces continued from prior solution; exact LP at sampled poses. Extra checks compare individual persistent cell loads.",
        budget_rule="each external optimizer or LP logged before invocation, even failure. Analytical roots and algebraic inverse calculations separate from numerical optimizer invocations"))


def state(cfg, bundle, side, pose, lift=0.):
    return c.pose_at(cfg, *bundle, pose, side, lift)


def support(side):
    return int(side == "R")


def geom(st, side, lift):
    if st is None:
        return "closure"
    z = st if side == "R" else dict(st, pressure_lowest_m=st["pressure_lowest_m"][::-1])
    issue = s.strict(z, airborne_left=lift > 0.)
    if issue:
        return issue
    if np.max(abs(st["motor_deg"])) > 49. + 1.e-7:
        return "active49"
    i = 1-support(side)
    if abs(st["pressure_lowest_m"][i] - lift) > 1.e-7:
        return "sole_gap_target"
    if abs(st["pressure_lowest_m"][1-i]) > 1.e-7:
        return "support_gap"
    return None


def system(st, bundle, side, zero=False, lift=0., pitch=PITCH, cap=CAP, pressure=80.):
    k = support(side)
    mode = ("E","E") if not lift else (("E","") if k == 0 else ("","E"))
    sys0 = n.build(st, bundle[0], mode, bundle[3], reference="local_CPE", mass=15., method="body_only", cap=cap)
    if sys0 is None:
        return None, None
    bounds = list(sys0["bounds"])
    counts = [0, 0]
    ids = []
    for i, point in enumerate(sys0["points"]):
        j = point[0]
        ids.append(j*CELLS+counts[j])
        counts[j] += 1
        if zero and j != k:
            bounds[3*i:3*i+3] = [(0.,0.)]*3
        else:
            bounds[3*i+2] = (0., bounds[3*i+2][1]*pressure/100.)
    assert all(num == (CELLS if "E" in mode[j] else 0) for j,num in enumerate(counts))
    pitch_cols = sys0["qF"][[1,4]]
    gravity = sys0["q"][[1,4]]
    sys0.update(bounds=bounds, ub=sparse.vstack((sys0["ub"],pitch_cols,-pitch_cols),format="csr"),
                u=np.r_[sys0["u"],pitch-gravity,pitch+gravity])
    return sys0, np.array(ids, dtype=int)


def balance_metrics(st, model, grid_ids, x, side, zero=False, pitch=PITCH, cap=CAP, pressure=80.):
    met = s.detailed(st, model, x, certificate=True)
    g = s.margins(met, dict(state=st), cap)
    g.update(active49_deg=49.-abs(st["motor_deg"]).max(),
             pitch_Nm=pitch-np.max(abs(met["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"][:,1])),
             pressure_kPa=pressure-max(met["peak_pressure_kPa"]))
    k = support(side)
    valid = s.is_valid(met, False,cap) and g["pitch_Nm"]>=-1.e-7 and g["pressure_kPa"]>=-1.e-6
    grid = np.zeros((NGRID,3))
    grid[grid_ids] = x[:-1].reshape(-1,3)
    zero_grid = grid[(1-k)*CELLS:(2-k)*CELLS]
    valid &= not zero or (abs(zero_grid).max()<=1.e-5 and abs(met["foot_load_N"][1-k]).max()<=1.e-5
                          and abs(met["foot_load_N"][k,2]-TOTAL)<=1.e-5)
    virtual = c.compare_power(st, met)
    met.pop('pressure_and_traction_certificate')
    valid &= virtual["combined_peak_error_Nm"] < 1.e-6
    full = dict(met, accepted=bool(valid), issue=None if valid else "residual_or_limits", margins=g,
                state=n.frame_data(st), sole_orientation_world=st["orientation"],
                leg_twist_rad=st["st"]["gg"]["pose"][0,5:].tolist() if "pose" in st["st"]["gg"] else None,
                transmission_sine=s.phase_margin(st)[0], upper_sigma_min=s.phase_margin(st)[1],
                virtual_work=virtual, pressure_grid_N=grid, active_grid_identifiers=grid_ids,
                pressure_kPa_per_cell=grid[:,2]*40.0)
    return full


def proximity(model, ids, reference, weight_motor=.005):
    """L1 projection to persistent cell loads, with a small motor epigraph cost."""
    a = model["ub"]
    b = sparse.csr_matrix(model["eq"])
    ref = reference[ids].ravel()
    length = len(ref)
    Q = sparse.hstack((sparse.eye(length,format="csr"),sparse.csr_matrix((length,1))),format="csr")
    I = -sparse.eye(length,format="csr")
    # Ties between neighbouring cells are deterministic within one solver,
    # and the actual changes are measured independently after each solve.
    weights = np.ones((len(ids),3))
    weights[:,:2] = 1.4
    matrix = dict(eq=sparse.hstack((b,sparse.csr_matrix((b.shape[0],length))),format="csr"),b=model["b"],
                  ub=sparse.vstack((sparse.hstack((a,sparse.csr_matrix((a.shape[0],length))),format="csr"),
                                    sparse.hstack((Q,I),format="csr"),sparse.hstack((-Q,I),format="csr")),format="csr"),
                  u=np.r_[model["u"],ref,-ref], bounds=model["bounds"]+[(0.,None)]*length,
                  obj=np.r_[np.zeros(length),weight_motor,weights.ravel()])
    return matrix


def validate(log, cfg, bundle, side, pose, label, *, zero=False, lift=0., reference=None, method="highs-ds",
             pitch=PITCH, cap=CAP, pressure=80., allow_geometry=None):
    st = state(cfg,bundle,side,pose,lift)
    issue = geom(st,side,lift)
    row = dict(accepted=False, pose=pose, side=side, lift_m=lift, zero=zero, label=label, issue=issue)
    if st is not None:
        row.update(state=n.frame_data(st), geometry_margins=s.geometry_margin(st))
    if issue and issue != allow_geometry:
        return row
    sys0, ids = system(st,bundle,side,zero,lift,pitch,cap,pressure)
    if sys0 is None:
        return dict(row,issue="pressure_geometry")
    mat = sys0 if reference is None else proximity(sys0,ids,reference)
    fit = log.lp(label,mat,method=method)
    if not fit.success:
        return dict(row,issue=f"LP_{fit.status}", solver_message=fit.message)
    row.update(balance_metrics(st,sys0,ids,fit.x[:len(sys0["obj"])],side,zero,pitch,cap,pressure))
    return row


def old_grid(row, support_side=None):
    z = np.zeros((NGRID,3))
    shift = support_side * CELLS if support_side is not None else 0
    for p in row["pressure_and_traction_certificate"]:
        z[p["cell"]+shift] = p["force_N"]
    return z


def mirrored_grid(x):
    # Grid order is x-major, then lateral y. World polar forces mirror.
    return x.reshape(2,36,20,3)[::-1,:,::-1].reshape(NGRID,3)*np.array([1.,-1.,1.])


def check_old_vector(st, bundle, old, log, key):
    mat, ids = system(st,bundle,"R",pressure=100.)
    x = np.r_[old_grid(old)[ids].ravel(),old["peak_Nm"]]
    r = balance_metrics(st,mat,ids,x,"R",pressure=100.)
    assert r["accepted"] and abs(r["peak_Nm"]-old["peak_Nm"])<1.e-6, (r["peak_Nm"], old["peak_Nm"], r["margins"], r["virtual_work"]["combined_peak_error_Nm"])
    r["label"] = key
    return r


