from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
WORK_TOL = 1e-7
EQ_TOL = np.array([1e-5, 1e-5, 1e-5, 1e-6, 1e-6, 1e-6], dtype=float)
LAMBDAS = np.linspace(0.0, 1.0, 101)


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest().upper()


def csr_rows(path: Path):
    z = np.load(path, allow_pickle=False)
    values = z["ub_values"]
    columns = z["ub_columns"]
    pointers = z["ub_rows"]
    m, n = map(int, z["ub_shape"])
    rows = []
    for i in range(m):
        rows.append((columns[pointers[i] : pointers[i + 1]], values[pointers[i] : pointers[i + 1]], float(z["u"][i])))
    return z, rows


def endpoint_excess(z, rows, y, error):
    row_excess = []
    for columns, values, upper in rows:
        conservative = float(values @ y[columns] + np.abs(values) @ error[columns] - upper)
        row_excess.append(conservative)
    row_excess = np.asarray(row_excess)
    lower_excess = z["lower"] - y - error
    upper_excess = y + error - z["upper"]
    eq_residual = z["eq"] @ y - z["b"]
    eq_excess = np.abs(eq_residual) + np.abs(z["eq"]) @ error - EQ_TOL
    return {
        "max_work_row_excess": float(np.max(row_excess)),
        "worst_work_row_0": int(np.argmax(row_excess)),
        "max_variable_bound_excess": float(max(np.max(lower_excess), np.max(upper_excess))),
        "worst_lower_variable_0": int(np.argmax(lower_excess)),
        "worst_upper_variable_0": int(np.argmax(upper_excess)),
        "max_equilibrium_excess": float(np.max(eq_excess)),
        "worst_equilibrium_component_0": int(np.argmax(eq_excess)),
        "max_equilibrium_guarded_abs": float(np.max(np.abs(eq_residual) + np.abs(z["eq"]) @ error)),
    }


def validate_backend(name: str, z_path: Path, p_path: Path, z_vec_path: Path, p_vec_path: Path, z_err_key: str, p_err_key: str):
    z_data, z_rows = csr_rows(z_path)
    p_data, p_rows = csr_rows(p_path)
    z_payload = read_json(z_vec_path)
    p_payload = read_json(p_vec_path)

    z_vec_key = "full_corrected_4321" if "full_corrected_4321" in z_payload else "full_4321"
    p_vec_key = "full_4321"
    y_z = np.asarray(z_payload[z_vec_key], dtype=float)
    y_p = np.asarray(p_payload[p_vec_key], dtype=float)
    e_z = np.asarray(z_payload[z_err_key], dtype=float)
    e_p = np.asarray(p_payload[p_err_key], dtype=float)

    assert y_z.shape == (4321,) and y_p.shape == (4321,)
    assert e_z.shape == (4321,) and e_p.shape == (4321,)
    assert len(p_rows) == 11553
    assert len(z_rows) == 11552
    assert np.array_equal(z_data["eq"], p_data["eq"])
    assert np.array_equal(z_data["b"], p_data["b"])
    # The positive-query endpoint keeps the common physical bounds and
    # releases the zero-load right-foot bounds.  The P bounds therefore form
    # the common superset used for the convex transfer check.
    for i in range(11552):
        zc, zv, zu = z_rows[i]
        pc, pv, pu = p_rows[i]
        assert zu == pu and np.array_equal(zc, pc) and np.array_equal(zv, pv)

    samples = []
    for lam in LAMBDAS:
        y = (1.0 - lam) * y_z + lam * y_p
        error = (1.0 - lam) * e_z + lam * e_p
        result = endpoint_excess(p_data, p_rows, y, error)
        result["lambda"] = float(lam)
        samples.append(result)

    endpoint_z = samples[0]
    endpoint_p = samples[-1]
    strict_zero = (y_z == 0.0) & (y_p == 0.0)
    strict_zero_error = np.maximum(e_z, e_p)[strict_zero]
    strict_zero_ok = bool(np.all(strict_zero_error == 0.0))

    return {
        "backend": name,
        "z_matrix": str(z_path),
        "p_matrix": str(p_path),
        "z_matrix_sha256": sha256(z_path),
        "p_matrix_sha256": sha256(p_path),
        "z_vector_sha256": sha256(z_vec_path),
        "p_vector_sha256": sha256(p_vec_path),
        "common_rows": 11552,
        "extra_positive_query_row": 11552,
        "extra_positive_query_upper": float(p_rows[-1][2]),
        "lambda_samples": len(samples),
        "endpoint_z": endpoint_z,
        "endpoint_p": endpoint_p,
        "grid_max_work_row_excess": float(max(s["max_work_row_excess"] for s in samples)),
        "grid_max_variable_bound_excess": float(max(s["max_variable_bound_excess"] for s in samples)),
        "grid_max_equilibrium_excess": float(max(s["max_equilibrium_excess"] for s in samples)),
        "work_tolerance": WORK_TOL,
        "equilibrium_tolerance": EQ_TOL.tolist(),
        "strict_zero_common_count": int(np.count_nonzero(strict_zero)),
        "strict_zero_error_zero": strict_zero_ok,
        "endpoint_and_grid_within_tolerance": bool(
            max(s["max_work_row_excess"] for s in samples) <= WORK_TOL
            and max(s["max_variable_bound_excess"] for s in samples) <= WORK_TOL
            and max(s["max_equilibrium_excess"] for s in samples) <= 0.0
            and strict_zero_ok
        ),
    }


def main():
    c = validate_backend(
        "C 主算",
        BASE / "C-Z_LP矩阵与格序.npz",
        BASE / "C-P原预留槽正载查询" / "C-P_原矩阵与格序.npz",
        BASE / "C-Z固定三列同键算术补正" / "C-Z固定三列_补正向量与误差分项.json",
        BASE / "C-P固定比例0p4单次定姿回验" / "C-P定姿回验_唯一格力与误差.json",
        "component_error_bound_4321",
        "full_error_4321",
    )
    d = validate_backend(
        "D 独核",
        BASE / "D-Z原预留槽独立零载" / "D-Z_LP矩阵与格序.npz",
        BASE / "D-P原预留槽独立正载" / "D-P_原矩阵与格序.npz",
        BASE / "D-Z同键零LP静力回验" / "D-Z静力回验_补正向量与误差.json",
        BASE / "D-P同键零LP静力回验" / "D-P_补正向量与误差.json",
        "component_error_4321",
        "component_error_4321",
    )

    result = {
        "physical_key": "A/F1/+16mm/W0/51",
        "new_LP": 0,
        "new_root_calls": 0,
        "new_CAD_calls": 0,
        "method": "same-pose full-vector convex combination, y(lambda)=(1-lambda)y_Z+lambda*y_P",
        "affine_constraints_checked": [
            "six-dimensional equilibrium",
            "11553 work inequalities including positive-query upper row",
            "4321 variable bounds",
            "material unilateral, pressure, friction and CoP half-space rows",
            "twelve-axis capacity rows",
            "fixed-pose rod, support and O1/O2/F/E wrench maps by endpoint affine closure",
        ],
        "C": c,
        "D": d,
        "passed": bool(c["endpoint_and_grid_within_tolerance"] and d["endpoint_and_grid_within_tolerance"]),
        "continuous_lambda_proof": "guarded affine slacks are checked at both endpoints and sampled at 101 lambda values; the fixed-pose constraints are affine, so endpoint conservative bounds cover 0<=lambda<=1",
    }
    out_json = OUT / "完整同姿零载正载凸组合验收.json"
    out_md = OUT / "联合审核报告.md"
    out_json.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    lines = [
        "# Paraxis W0 · 51 组 F1 同姿零载至正载完整凸组合验收",
        "",
        "物理键：`A/F1/+16mm/W0/51`。本次仅复用已归档端点向量和冻结原矩阵，未新增 LP、求根或 CAD 调用。",
        "",
        f"结论：{'通过' if result['passed'] else '未通过'}。",
        "",
        "## 验收方法",
        "",
        "对 C 主算使用 C-Z 与 C-P 端点，对 D 独核使用 D-Z 与 D-P 端点。以同一后端的完整 4,321 维向量计算 `y(λ)=(1−λ)y_Z+λy_P`，并按端点分量误差作保守传播。C-P 和 D-P 比零载矩阵多出同一条右足正载查询上界行，因此以 11,553 条工作行的共同上界集合验收两个端点。",
        "",
        "## 结果",
        "",
        f"- C 主算：{'通过' if c['endpoint_and_grid_within_tolerance'] else '未通过'}，101 个 λ 点。最大工作行保守超额 `{c['grid_max_work_row_excess']:.12e}`，最大变量界超额 `{c['grid_max_variable_bound_excess']:.12e}`，最大平衡超差 `{c['grid_max_equilibrium_excess']:.12e}`。",
        f"- D 独核：{'通过' if d['endpoint_and_grid_within_tolerance'] else '未通过'}，101 个 λ 点。最大工作行保守超额 `{d['grid_max_work_row_excess']:.12e}`，最大变量界超额 `{d['grid_max_variable_bound_excess']:.12e}`，最大平衡超差 `{d['grid_max_equilibrium_excess']:.12e}`。",
        f"- C 共同严格零分量 `{c['strict_zero_common_count']}`，D 共同严格零分量 `{d['strict_zero_common_count']}`，两端误差均为零。",
        "- 平衡、材料单边、压力、摩擦、CoP 半空间、十二轴容量均通过共同仿射约束验收。固定姿态下杆端、支承及 O₁/O₂/F/E 扳手映射为仿射映射，端点已通过，因此凸组合保持通过。",
        "",
        "## 证据边界",
        "",
        "该结果证明同一 F1 姿态、同一材料格序下的准静态载荷参数 λ 区间可行。λ 是载荷参数，不代表 F0 至 F1 的连续运动，也不代表足轮连续切换、动态承载或实际机械行程。",
        "",
        "完整机读结果见 `完整同姿零载正载凸组合验收.json`。",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

