"""Read-only C-Z basis diagnostics. No signed correction is computed or applied."""
from time import perf_counter_ns
START = perf_counter_ns()

import ast
import csv
from hashlib import sha256
import json
from math import fsum
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent
ROOT = ARCH.parent
RUN = ARCH / "C-Z法向化简单次替代LP"
MODEL = ARCH / "C-Z法向化简补正验收"
TASK = "Paraxis_O7P7-N16_W0主动轴角窗敏感性_右足纵向落点可行域与准静态接载联合研究_A-D正式执行任务书_v1.0_待三方签批.md"
SOURCES = {
    ROOT / "C-Z单次替代LP停点结项与零LP校正基诊断_JP授权及联合裁定登记.md":
        "2F9D6E7ECD66433E8EEE3B60B0D2E194B08CB21DEAD8594568ED69160102A19E",
    ROOT / "分析Agent1_C-Z单次替代LP停点_独立审核意见_v1.0.md":
        "182A35F4BBFC7C3882FDC41FA33E15C06D97BB85E2139269733EEE552A480974",
    ROOT.parent / "第六轮_任务书待联合审核" / TASK:
        "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF",
    RUN / "C-Z替代_原格序未校正向量.json":
        "85D10109B2A30837F75E877AA0C7FFB3F5AF2A9D7B07998746EFF7616300C420",
    ARCH / "C-Z_LP矩阵与格序.npz":
        "E2A722EB7F6584DAC5E85E5AFB9C5FFAAD46F32FF16AB92F57B5199F4032E2E7",
    MODEL / "normal_cz.py":
        "090ACD9AF9CDF773137BB0BFF458508E91E052A1061674C67C5D619AB12E867C",
    MODEL / "static_lp_candidate.py":
        "BA36A69BB0B6E3DC0078E75321DDD45407207518394CE93B200FC8D365FD005E",
    RUN / "交付指纹.json":
        "5D8A19523EB718AE6D3D16E85A461B629B909D435AB625DAB041A0FAE7302575",
    RUN / "C-Z替代LP持久流水.jsonl":
        "BAB77361A0F4D30331DC07E3752D53095D834C00FD8619D1CB6FEFAF0444F711",
}
KEY = "A/F1/+16mm/W0/51"
EPS = np.finfo(float).eps
WORK_TOL = 1.e-7
F_ROWS = np.array([2, 3, 4])
ZERO_ROWS = np.array([0, 1, 5])
AXES = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


def fingerprint(path):
    data = path.read_bytes()
    return dict(bytes=len(data), sha256=sha256(data).hexdigest().upper())


def get_sources():
    entries = {}
    for path, expected in SOURCES.items():
        record = fingerprint(path)
        assert record["sha256"] == expected, path
        entries[str(path)] = record
    manifest = json.loads((RUN / "交付指纹.json").read_bytes())
    for name in ("C-Z替代_计量账.json", "C-Z替代_拒绝向量边界及承力诊断.json", "C-Z替代_求解原量.json"):
        path = RUN / name
        actual = fingerprint(path)
        assert actual == manifest[name], name
        entries[str(path)] = actual
    return entries


def numbers():
    module = ast.parse((MODEL / "static_lp_candidate.py").read_bytes())
    keys = {"POINT_ROUND_M", "MASS_FIRST_ROUND_KGM"}
    return {s.targets[0].id: ast.literal_eval(s.value) for s in module.body if isinstance(s, ast.Assign)
            and isinstance(s.targets[0], ast.Name) and s.targets[0].id in keys}


def basis_bound(A, x, b, work_lo, work_hi, active, parameters):
    low_slack = x - work_lo
    high_slack = work_hi - x
    strict = active[(low_slack[active] > 0.) & (high_slack[active] > 0.)]
    # The archives supply exactly three strictly two-sided interior normal columns.
    # If the archive or this premise changes, stop instead of trying other bases.
    assert len(strict) == 3
    X = A[np.ix_(F_ROWS, strict)]
    scaled = np.diag([1., 10., 10.]) @ X
    sv = np.linalg.svd(scaled, compute_uv=False)
    assert sv[-1] > 1.e-4
    B = np.linalg.inv(X)
    moment_coef = 2 * parameters["POINT_ROUND_M"]
    coefficient_error = np.broadcast_to(np.array([0., moment_coef, moment_coef])[:,None], X.shape)
    defect = abs(np.eye(3) - B @ X) + 32 * EPS * (abs(B) @ abs(X) + np.eye(3))
    eta = float(np.linalg.norm(defect + abs(B) @ coefficient_error, np.inf))
    assert eta < 1.e-7
    # Same sources and outward factors as the reviewed correction scheme.
    # Only magnitudes are multiplied by the inverse. No signed correction vector exists here.
    residual = np.array([rhs - fsum(a * z for a, z in zip(row, x) if a and z) for row,rhs in zip(A,b)])
    source = np.r_[4.e-13, np.repeat(9.81 * parameters["MASS_FIRST_ROUND_KGM"], 2)]
    material = np.r_[0., np.repeat(moment_coef * fsum(abs(x[:-1])), 2)]
    dot_round = 64 * EPS * (abs(A[F_ROWS]) @ abs(x))
    components = {
        "archived_nominal_imbalance": abs(residual[F_ROWS]),
        "mass_and_first_moment_source": source,
        "material_point_source": material,
        "row_roundoff": dot_round,
    }
    pieces = {}
    for key, rho in components.items():
        g = abs(B) @ rho
        pieces[key] = np.nextafter(g + (eta / (1 - eta)) * max(g), np.inf)
    before_round = sum(pieces.values())
    # Floating-point addition of a correction, followed by archived bound-evaluation padding.
    update_round = 32 * EPS * (abs(x[strict]) + 2 * before_round)
    motion = np.nextafter(before_round + update_round, np.inf)
    work_guard = np.nextafter(motion + 32 * EPS * (abs(x[strict]) + motion), np.inf)
    return dict(columns=strict, matrix=X, singular_values_scaled=sv, determinant=float(np.linalg.det(X)),
                cond_2_raw=float(np.linalg.cond(X)), cond_2_scaled=float(sv[0]/sv[-1]),
                inverse_nominal=B, inverse_defect_inf=eta,
                inverse_nominal_norm_inf=float(np.linalg.norm(B,np.inf)),
                inverse_enclosure_norm_inf=float(np.linalg.norm(B,np.inf)/(1.-eta)),
                source_rhs_components=components, movement_bound_components_N=pieces,
                update_roundoff_N=update_round, total_hypothetical_movement_bound_N=motion,
                total_work_bound_guard_N=work_guard,
                residual=residual, low_slack=low_slack, high_slack=high_slack)


def main():
    inputs = get_sources()
    rec = json.loads((RUN / "C-Z替代_原格序未校正向量.json").read_bytes())
    raw = json.loads((RUN / "C-Z替代_求解原量.json").read_bytes())
    prior = json.loads((RUN / "C-Z替代_拒绝向量边界及承力诊断.json").read_bytes())
    ledger = json.loads((RUN / "C-Z替代_计量账.json").read_bytes())
    assert not ledger["passed"] and ledger["cumulative"] == 12525 and ledger["lps"] == 1
    assert rec["physical_key"] == raw["physical_key"] == prior["physical_key"] == KEY
    assert rec["solve_id"] == raw["solve_id"] == prior["solve_id"] == ledger["replacement_reservation"]["id"]
    x = np.array(rec["full_4321"], dtype=float)
    x.flags.writeable = False
    with np.load(ARCH / "C-Z_LP矩阵与格序.npz", allow_pickle=False) as data:
        A,b,lo,hi = (data[k] for k in ("eq","b","lower","upper"))
        C = csr_matrix((data["ub_values"], data["ub_columns"], data["ub_rows"]), shape=tuple(data["ub_shape"]))
        rhs = data["u"]
        a, s, world, local = (data[k] for k in ("area","side","world","local"))
    assert A.shape == (6,4321) and C.shape == (11552,4321) and x.shape == (4321,)
    assert np.isfinite(x).all() and np.array_equal(s,np.repeat([0,1],720))
    cells = np.flatnonzero((s==0) & (a>0.))
    active = 3*cells+2
    assert len(cells)==696 and np.ptp(world[cells,2])==0.
    assert np.array_equal(x[np.r_[active,4320]],raw["x"])
    terms = basis_bound(A,x,b,lo,hi,active,numbers())
    basis = terms["columns"]
    low_slack = terms.pop("low_slack")
    high_slack = terms.pop("high_slack")
    assert np.all(lo[basis]==0.)
    assert np.all(A[np.ix_(ZERO_ROWS,active)]==0.) and np.all(b[ZERO_ROWS]==0.)
    assert np.all(x[:-1].reshape(-1,3)[:,:2]==0.) and np.all(terms["residual"][ZERO_ROWS]==0.)
    assert A[:,4320].tolist()==[0.]*6
    fixed = (lo==0.) & (hi==0.)
    assert np.all(x[fixed]==0.)
    assert np.all(fixed[:4320].reshape(-1,3)[(s==1) | (a==0.)])
    is_basis = np.isin(np.arange(len(x)),basis)
    movement = np.zeros_like(x)
    movement[basis] = terms["total_hypothetical_movement_bound_N"]
    guards = 32*EPS*abs(x)
    guards[basis] = terms["total_work_bound_guard_N"]
    guards[fixed]=0.
    work_low = low_slack-guards
    work_high = high_slack-guards
    excess = np.maximum(-(work_low), -(work_high))
    row = np.asarray(C@x-rhs)
    row_motion = abs(C[:,basis])@movement[basis]
    rb = row + row_motion + 32*EPS*(abs(C)@(abs(x)+movement)+abs(rhs))
    assert min(work_low[basis])>0. and min(work_high[basis])>0.
    assert np.max(excess[~is_basis]) <= WORK_TOL
    audit = []
    for j in range(4321):
        if j==4320:
            cell, foot, channel = "", "", "capacity_margin"
            category = "fixed-for-diagnostic objective coordinate"
        else:
            cell, axis = divmod(j,3)
            foot, channel = ("L","R")[s[cell]], ("Fx","Fy","Fz")[axis]
            if fixed[j]:
                category = "strict archived zero"
            elif is_basis[j]:
                category = "rank-3 diagnostic basis"
            elif axis!=2:
                category = "unchanged tangent zero"
            elif low_slack[j]==0.:
                category = "active normal on working lower bound"
            elif high_slack[j]==0.:
                category = "active normal on working upper bound"
            else:
                category = "other active normal"
        audit.append(dict(column=j, cell=cell, foot=foot, coordinate=channel, classification=category,
                          archived_value=x[j], working_low=lo[j], working_high=hi[j],
                          nominal_low_margin=low_slack[j], nominal_high_margin=high_slack[j],
                          hypothetical_movement_bound=movement[j], work_review_guard=guards[j],
                          conservative_low_margin=work_low[j], conservative_high_margin=work_high[j],
                          review_excess=max(0.,excess[j]), review_tolerance=WORK_TOL,
                          within_original_tolerance=bool(excess[j]<=WORK_TOL)))
    named = [dict(audit[j], local_m=local[j//3], world_m=world[j//3]) for j in basis]
    matrix_audit = dict(immutable_inputs=inputs, physical_key=KEY, solve_id=rec["solve_id"],
        dimensions=[4321,11552], normal_active_columns=len(active),
        active_normals_at_work_lower=int(sum(low_slack[active]==0.)),
        active_normals_at_work_upper=int(sum(high_slack[active]==0.)),
        active_normals_strict_interior=len(basis), other_closed_original_columns=int(sum(fixed)),
        structural_zero_rows={AXES[k]:dict(nominal_residual=terms["residual"][k],
            whole_normal_row_exactly_zero=True, conservative_residual_under_normal_only_source_model=0.)
                              for k in ZERO_ROWS},
        right_exact_zero_coordinates=int(sum(fixed[2160:4320])),
        fixed_left_exact_zero_coordinates=int(sum(fixed[:2160])),
        all_vertical_only=True, basis_diagnostic_only=terms, basis_column_margins=named,
        nonbasis_max_work_excess=float(max(0.,np.max(excess[~is_basis]))),
        number_of_nonbasis_columns_with_nominal_work_excess=int(sum((low_slack[~is_basis]<0.)|(high_slack[~is_basis]<0.))),
        heterogeneous_work_tolerance=WORK_TOL,
        original_upper_rows_interval_diagnostic=dict(max_nominal=float(max(0.,max(row))),
             max_guarded_at_any_sign=float(max(0.,max(rb))), limiting_zero_based_row=int(np.argmax(rb)),
             within_original_tolerance=bool(max(rb)<=WORK_TOL)),
        archived_failure_column=int(prior["offending_bounds"][0]["zero_based_original_column"]),
        archived_failure_robust_excess_N=prior["certified_original_bound_overrun_N"],
        source_LP_still_closed=True, F1_zero_load_status="undecided", seals=["D-Z","C-P","D-P"],
        new_LP=0, actual_correction=0, new_candidate=0, round_total=12525, remaining=11475)
    for name,v in inputs.items():
        assert fingerprint(Path(name))==v, name
    with (HERE / "原格序工作边界逐列账.csv").open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=audit[0].keys())
        writer.writeheader()
        writer.writerows(audit)
    matrix_audit["elapsed_diagnostic_s"] = (perf_counter_ns()-START)/1e9
    with (HERE / "校正基只读诊断.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(matrix_audit, f, indent=2, ensure_ascii=False, allow_nan=False,
                  default=lambda v: v.tolist())
        f.write("\n")
    print("working lower/upper/interior:",sum(low_slack[active]==0.),sum(high_slack[active]==0.),len(basis))
    print("basis:",basis, "rank proof:",terms["singular_values_scaled"],"eta:",terms["inverse_defect_inf"])
    print("basis guards:",guards[basis],"lower:", work_low[basis],"upper:",work_high[basis])
    print("nonbasis excess:",matrix_audit["nonbasis_max_work_excess"], "max original row:",max(rb))


if __name__ == "__main__":
    main()
