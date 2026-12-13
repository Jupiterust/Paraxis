"""Read-only checks for the D working row and both right-floor-normal query rows."""
import csv
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

import numpy as np


OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
NAMES = {
    "DZ": "D-Z原预留槽独立零载/D-Z_LP矩阵与格序.npz",
    "DP": "D-P原预留槽独立正载/D-P_原矩阵与格序.npz",
    "CP": "C-P原预留槽正载查询/C-P_原矩阵与格序.npz",
}
INPUTS = json.loads((OUT / "F1双后端格力交接_依赖指纹.json").read_bytes())
ROW = 11541
COLS = [0, 1, 2, 3, 5, 62]
TOL = Fraction(1, 10000000)
EPS = Fraction(1, 2**52)


def input_path(relative):
    p = ROOT / relative
    raw = p.read_bytes()
    rec = INPUTS[str(Path(relative))]
    assert rec["sha256"] == sha256(raw).hexdigest().upper() and len(raw) == rec["bytes"], p
    return p


def qs(values):
    return [Fraction(float(v)) for v in values]


def dot(a, b):
    return sum((u * v for u, v in zip(a, b)), Fraction(0))


def row(m, i):
    start, end = m["ub_rows"][i:i + 2]
    return m["ub_columns"][start:end], m["ub_values"][start:end], float(m["u"][i])


def inverse(m):
    matrix = [r + [Fraction(i == j) for j in range(len(m))] for i, r in enumerate(m)]
    for i in range(len(m)):
        j = next(j for j in range(i, len(m)) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        pivot = matrix[i][i]
        matrix[i] = [v / pivot for v in matrix[i]]
        for j, r in enumerate(matrix):
            if j != i and r[i]:
                matrix[j] = [a - r[i] * b for a, b in zip(r, matrix[i])]
    return [r[len(m):] for r in matrix]


def info(value):
    nearby = float(value)
    lower = nearby if Fraction(nearby) <= value else float(np.nextafter(nearby, -np.inf))
    upper = nearby if Fraction(nearby) >= value else float(np.nextafter(nearby, np.inf))
    return dict(nearest=nearby, lower=lower, upper=upper, exact=str(value))


def endpoint(label, matrix, cols, coeff, rhs):
    directory, name = (
        ("D-Z同键零LP静力回验", "D-Z静力回验_补正向量与误差.json") if label == "DZ"
        else ("D-P同键零LP静力回验", "D-P_补正向量与误差.json")
    )
    data = json.loads(input_path(f"{directory}/{name}").read_bytes())
    x = qs(data["full_4321"])
    e = qs(data["component_error_4321"])
    correction = data["correction"]
    assert correction["columns"] == COLS and all(e[j] == 0 for j in range(4321) if j not in COLS)
    assert qs(correction["correction_component_bound_N"]) == [e[j] for j in COLS]
    xc, ec = [x[j] for j in cols], [e[j] for j in cols]
    absolute = list(map(abs, coeff))
    nominal_lhs = dot(coeff, xc)
    magnitude = dot(absolute, list(map(abs, xc)))
    force_guard = dot(absolute, ec)
    scale = magnitude + force_guard + abs(rhs)
    # Splitting multiply/add, residual subtraction and bound accumulation for a
    # hypothetical plain float sum. The actual upper bound uses exact rationals.
    u = EPS / 2
    n = len(coeff)
    gamma = lambda k: (k*u)/(1-k*u)
    matmul_guard = gamma(2*n) * (magnitude + force_guard)
    subtract_guard = u * (abs(nominal_lhs) + matmul_guard + abs(rhs))
    final_add_guard = gamma(4) * (scale + matmul_guard + subtract_guard)
    old_guard = 32*EPS * (magnitude + abs(rhs))
    exact_excess = nominal_lhs - rhs + force_guard
    conservative = exact_excess + old_guard
    float_guard = matmul_guard + subtract_guard + final_add_guard
    # Recover the provenance of the archived force band. This decomposition
    # uses an exact inverse of the frozen 6x6 block and does not alter any load.
    A = [qs(v) for v in matrix["eq"]]
    B_inv = inverse([[a[j] for j in COLS] for a in A])
    col_to_a = dict(zip(cols, absolute))
    row_rhs_gain = [sum(col_to_a.get(j, 0) * abs(B_inv[k][i]) for k, j in enumerate(COLS))
                    for i in range(6)]
    inv_defect = Fraction(correction["inverse_residual"])
    magnitudes_per_eq = [dot(list(map(abs, a)), list(map(abs, x))) for a in A]
    source_groups = dict(
        archived_balance_residual=list(map(abs, qs(correction["corrected_residual_6"]))),
        gravity_force_source=qs([4e-13]*3+[0.]*3),
        gravity_moment_first_moment_source=qs([0.]*3+[9.81e-11]*3),
        world_material_point_source=[Fraction(0)]*3 + [Fraction(4e-12)*sum(map(abs, x[:-1]))]*3,
        balance_arithmetic_64eps=[64*EPS*val for val in magnitudes_per_eq],
    )
    group_impacts = {key: dot(row_rhs_gain, group)/(1-inv_defect)
                     for key, group in source_groups.items()}
    reconciliation = force_guard - sum(group_impacts.values())
    assert abs(reconciliation) < Fraction(1, 10**18)
    parts = {key: [float(v) for v in group] for key, group in source_groups.items()}
    return (dict(nominal_lhs=info(nominal_lhs), exact_excess_before_guard=info(nominal_lhs-rhs),
                 archive_force_guard=info(force_guard), archived_recipe_rounding_guard=info(old_guard),
                 conservative_excess=info(conservative), hypothetical_float_work_guard=info(float_guard),
                 remaining_under_1e_7=info(TOL-conservative),
                 dot_operation_guards={k:info(v) for k,v in dict(
                     matrix_products_and_sums=matmul_guard, residual_subtraction=subtract_guard,
                     bound_addition=final_add_guard).items()},
                 per_group_balance_rhs_provenance=parts,
                 per_group_row_force_guard={key: float(v) for key, v in group_impacts.items()},
                 archive_inverse_and_float_reconciliation=float(reconciliation),
                 correction_columns=[dict(column=j, coefficient=float(dict(zip(cols,coeff)).get(j,0)),
                                          archived_error_N=float(e[j])) for j in COLS]),
            conservative, exact_excess, scale)


def check_queries(positive):
    columns, coeffs, rhs = row(positive, 11552)
    right = positive["side"] == 1
    right_indices = np.flatnonzero(right)
    zeros = np.flatnonzero(right & (positive["area"] == 0))
    active = np.flatnonzero(right & (positive["area"] > 0))
    assert np.array_equal(columns, 3*right_indices+2) and np.all(coeffs == 1.)
    assert len(zeros) == 24 and len(active) == 696 and len(columns) == 720
    removed = (3*zeros[:,None]+np.arange(3)).ravel()
    assert np.all(positive["lower"][removed] == 0.) and np.all(positive["upper"][removed] == 0.)
    assert np.array_equal(positive["eq"][:3,columns], np.tile([[0.],[0.],[1.]],(1,720)))
    assert rhs == .99999998
    return dict(physical_axis_world=[0,0,1], right_columns=columns.tolist(),
                active_cell_local_indices=(active-720).tolist(),
                zero_area_cell_local_indices=(zeros-720).tolist(),
                positive_query_work_upper_N=rhs)


def main():
    files = {key: np.load(input_path(p),allow_pickle=False) for key,p in NAMES.items()}
    z,p,c = [files[k] for k in ("DZ","DP","CP")]
    cols, coeff, rhs = row(z,ROW)
    pcols, pcoeff, prhs = row(p,ROW)
    assert np.array_equal(cols,pcols) and np.array_equal(coeff,pcoeff) and rhs == prhs
    assert cols[-1] == 4320 and coeff[-1] == 11.16 and len(cols) == 2161
    with np.load(input_path("D_同姿冻结力学矩阵.npz"),allow_pickle=False) as m:
        g=m["gravity"][1]
        assert np.array_equal(-m["motor_map"][1,cols[:-1]],coeff[:-1])
        assert m["caps"][1]+g == rhs
    coeff_f, rhs_f = qs(coeff), Fraction(rhs)
    dz,bz,nz,sz = endpoint("DZ",z,cols,coeff_f,rhs_f)
    dp,bp,np_,sp = endpoint("DP",p,cols,coeff_f,rhs_f)
    analytical_bound = max(bz,bp)
    # Same bound is valid on the exact parametric segment by convexity. The
    # operation count for independent floating dot checks is bounded separately.
    assert analytical_bound < TOL
    query_C,query_D = check_queries(c),check_queries(p)
    assert query_C == query_D
    context = json.loads(input_path("F1同姿质量与支承接口原量.json").read_bytes())
    geometry = {}
    for foot in context["feet"]:
        U,V = (np.array(foot["k"][k]) for k in ("c_m","p_m"))
        rod = V-U
        lengths = np.linalg.norm(rod,axis=1)
        A = np.einsum("ij,ijk->ik",rod/lengths[:,None],np.array(foot["D_V"]))
        g_f = foot["g"]
        B = np.einsum("ij,ij->i",rod/lengths[:,None],
                      np.cross(g_f["a"], U-np.array(g_f["o"])))
        geometry[foot["side"]] = dict(rod_length_m=lengths.tolist(),
            crank_angles_math_deg=np.rad2deg(foot["k"]["theta_rad"]).tolist(),
            nominal_A=A.tolist(), nominal_A_determinant=float(np.linalg.det(A)),
            nominal_A_sigma_min=float(np.linalg.svd(A,compute_uv=False)[-1]), nominal_B=B.tolist(),
            pose_key=context["pose_key"])
    report = dict(row_0=ROW, nonzero_coefficients=len(cols), rhs=info(rhs_f), gravity_L_M2_Nm=float(g),
                  capacity_L_M2_Nm=11.16, D_Z=dz,D_P=dp, row_affine_endpoint_upper=info(analytical_bound),
                  row_affine_min_headroom=info(TOL-analytical_bound),
                  # Uniform stronger scenario also bounds naive floating multiply-adds
                  # with the unchanged error bands, not a rounded interior x snapshot.
                  uniform_rounded_row_recheck_bound=info(max(nz,np_)+
                      (2*len(cols)+10)*(EPS/2)/(1-(2*len(cols)+10)*(EPS/2))*max(sz,sp)),
                  query_C_D=query_C, frozen_interface_geometry=geometry,
                  new_LP=0, new_arithmetic_corrections=0, new_full_force_vectors=0)
    with (OUT / "A_B只读原量及接口几何.json").open("x",encoding="utf8",newline="\n") as f:
        json.dump(report,f,ensure_ascii=False,indent=2,allow_nan=False)
        f.write("\n")
    with (OUT / "D工作行11541原系数.csv").open("x",encoding="utf-8-sig",newline="") as f:
        w = csv.writer(f)
        w.writerow(("row_0","column_0","grid_side","grid_local_cell_0","component","coefficient","binary64_exact_hex"))
        for j,v in zip(cols,coeff):
            w.writerow((ROW,j,("L" if j<2160 else "R") if j<4320 else "capacity_fraction",
                        j//3%720 if j<4320 else "", "XYZ"[j%3] if j<4320 else "",repr(float(v)),float(v).hex()))
    print("Frozen row",ROW,"RHS",rhs,"bounds",float(bz),float(bp),"headroom",float(TOL-analytical_bound))
    print("Query verified",len(query_C["active_cell_local_indices"]),len(query_C["zero_area_cell_local_indices"]))
    print("Fixed-A metrics",[(k,v["nominal_A_determinant"],v["nominal_A_sigma_min"]) for k,v in geometry.items()])
    for file in files.values():
        file.close()


if __name__ == "__main__":
    main()
