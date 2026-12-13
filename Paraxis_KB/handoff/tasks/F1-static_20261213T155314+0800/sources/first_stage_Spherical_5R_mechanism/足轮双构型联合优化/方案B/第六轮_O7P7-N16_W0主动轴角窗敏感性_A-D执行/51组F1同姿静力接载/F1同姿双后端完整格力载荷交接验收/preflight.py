"""Read-only binding of archived endpoints. This script cannot generate a blend."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
KEY = "A/F1/+16mm/W0/51"
SPEC = {
    "C-Z": ("C-Z固定三列同键算术补正", "C-Z固定三列_完整格力与承力验收.json",
            "C-Z固定三列_补正向量与误差分项.json", "full_corrected_4321", "component_error_bound_4321",
            "C-Z_LP矩阵与格序.npz", "C-Z固定三列_执行账.json"),
    "C-P": ("C-P固定比例0p4单次定姿回验", "C-P定姿回验_完整约束及接口.json",
            "C-P定姿回验_唯一格力与误差.json", "full_4321", "full_error_4321",
            "C-P原预留槽正载查询/C-P_原矩阵与格序.npz", "C-P定姿回验_执行账.json"),
    "D-Z": ("D-Z同键零LP静力回验", "D-Z静力回验_完整约束及承力验收.json",
            "D-Z静力回验_补正向量与误差.json", "full_4321", "component_error_4321",
            "D-Z原预留槽独立零载/D-Z_LP矩阵与格序.npz", "D-Z静力回验_执行账.json"),
    "D-P": ("D-P同键零LP静力回验", "D-P_完整正载验收.json",
            "D-P_补正向量与误差.json", "full_4321", "component_error_4321",
            "D-P原预留槽独立正载/D-P_原矩阵与格序.npz", "D-P同键回验_调用账.json"),
}
PINNED_MANIFESTS = {
    "C-Z固定三列同键算术补正": "7215EC686DF5678761608A647CF7D4235F833497CFE70972D779635E06C74739",
    "C-P固定比例0p4单次定姿回验": "1112AA89532F29FD8BB88DC303AF641BA813BD1CE5CDAE05E553E9490929EED0",
    "D-Z同键零LP静力回验": "FD77083BA1E207023AFF487BFB3F79A2BDF60556D0A40C592492690E2BB0B4B6",
    "D-P同键零LP静力回验": "5DC4926155124474656A2367B9F8A10B855A05B2D4319849EE330C003E398AFE",
    "D-P原预留槽独立正载": "AB84830032FF3BB72BEA9E5E1289763F9CD14047112D650C7C5460B2625D1EFB",
}
AUDITS = (
    "../分析Agent1_C-Z固定三列同键算术补正_独立审核意见_v1.0.md",
    "../分析Agent1_C-P固定比例0p4单次定姿回验_独立审核意见_v1.0.md",
    "../分析Agent1_D-Z零LP归档补正与等价运行证据_独立审核意见_v1.0.md",
    "../分析Agent1_D-Z同键零LP静力回验_独立审核意见_v1.0.md",
    "分析Agent1_D-P同键零LP静力回验_独立审核意见_v1.0.md",
)


class Inputs:
    def __init__(self):
        self.files = {}

    def read(self, path, expected=None, source=None):
        path = (ROOT / path).resolve()
        data = path.read_bytes()
        info = dict(bytes=len(data), sha256=sha256(data).hexdigest().upper())
        if isinstance(expected, str):
            assert info["sha256"] == expected, path
        elif expected:
            assert info == {k: expected[k] for k in ("bytes", "sha256")}, path
        try:
            ref = str(path.relative_to(ROOT))
        except ValueError:
            ref = str(path)
        record = self.files.setdefault(ref, dict(info, expected_from=[]))
        assert all(record[k] == info[k] for k in ("sha256", "bytes")), path
        if source and source not in record["expected_from"]:
            record["expected_from"].append(source)
        return data, info["sha256"]

    def js(self, path, expected=None, source=None):
        raw, digest = self.read(path, expected, source)
        return json.loads(raw), digest

    def manifest(self, folder):
        path = ROOT / folder / "交付指纹.json"
        listing, _ = self.js(path, PINNED_MANIFESTS.get(folder), "已归档端点交付指纹" if folder in PINNED_MANIFESTS else None)
        for name, record in listing.items():
            self.read(path.parent / name, record, str(path.relative_to(ROOT)))

    def linked(self, data, source):
        if isinstance(data, dict):
            for key, value in data.items():
                if (isinstance(value, dict) and {"bytes", "sha256"} <= value.keys()
                        and Path(key).is_absolute()):
                    self.read(Path(key), value, source)
                else:
                    self.linked(value, source)
        elif isinstance(data, list):
            for value in data:
                self.linked(value, source)


def read_npz(book, path, expected=None):
    from io import BytesIO

    raw, digest = book.read(path, expected, "端点验收原件" if expected else None)
    with np.load(BytesIO(raw), allow_pickle=False) as data:
        return {k: data[k] for k in data.files}, digest


def endpoint(book, label, spec):
    folder, result_name, vec_name, x_key, e_key, matrix_path, bill_name = spec
    result, result_sha = book.js(f"{folder}/{result_name}")
    vector, vector_sha = book.js(f"{folder}/{vec_name}")
    bill, bill_sha = book.js(f"{folder}/{bill_name}")
    assert result["physical_key"] == bill["physical_key"] == KEY
    assert result["passed"] and not result["issues"] and bill["new_LP"] == 0
    assert vector.get("physical_key", KEY) == KEY
    assert np.all(np.asarray(result["wheel_forces_N"]) == 0)
    x, e = np.asarray(vector[x_key]), np.asarray(vector[e_key])
    assert x.shape == e.shape == (4321,) and np.isfinite(x).all() and np.isfinite(e).all() and (e >= 0).all()
    if "foot_grid_force_N" in result:
        assert np.array_equal(np.ravel(result["foot_grid_force_N"]), x[:-1])
        assert np.array_equal(np.ravel(result["component_guard_N"]), e[:-1])
    if label.endswith("Z"):
        assert result["normal"][1]["lower_N"] == result["normal"][1]["upper_N"] == 0
    else:
        assert 0 < result["right_normal_conservative_interval_N"][0] <= result["right_normal_conservative_interval_N"][1] < 1
    if label in ("C-Z", "C-P"):
        assert result["vector_sha256"] == vector_sha
    elif label == "D-Z":
        assert result["work_matrix_sha256"] == vector["matrix_sha256"] and result["review_id"] == vector["review_id"]
    else:
        assert np.array_equal(x, result["corrected_full_4321"]) and bill["complete_acceptance_sha256"] == result_sha

    matrix_sha = vector.get("original_matrix_sha256", vector.get("matrix_sha256", vector.get("D_matrix_sha256")))
    m, actual_sha = read_npz(book, matrix_path, matrix_sha)
    capacity = np.asarray(result["axis_capacity_lower_Nm"])
    card = dict(
        result=f"{folder}/{result_name}", result_sha256=result_sha, vector=f"{folder}/{vec_name}",
        vector_sha256=vector_sha, vector_field=x_key, error_field=e_key, bill=f"{folder}/{bill_name}", bill_sha256=bill_sha,
        matrix=matrix_path, matrix_sha256=actual_sha, archived_twelve_axis_margin_Nm=capacity.tolist(),
        archived_controlling_axis=result["axis_names"][np.argmin(capacity)], normal=result["normal"],
        right_interval=result.get("right_normal_conservative_interval_N", [0., 0.]),
        archived_weighted_CoP_margin_Nm=result["weighted_cop_lower_Nm"], capacity_fraction=float(x[-1]),
    )
    return card, m, x, e, result, vector, bill


def csr(m):
    return csr_matrix((m["ub_values"], m["ub_columns"], m["ub_rows"]), shape=tuple(m["ub_shape"]))


def bind_backend(book, name, zero, positive, frozen_expected):
    _, z, xz, ez, *_ = zero
    _, p, xp, ep, *_ = positive
    assert z["eq"].shape == p["eq"].shape == (6, 4321)
    assert tuple(z["ub_shape"]) == (11552, 4321) and tuple(p["ub_shape"]) == (11553, 4321)
    for k in ("eq", "b", "side", "local", "world", "area"):
        assert np.array_equal(z[k], p[k]), (name, k)
    assert (csr(z) - csr(p)[:-1]).nnz == 0
    assert np.array_equal(z["u"], p["u"][:-1])
    frozen, frozen_sha = read_npz(book, f"{name}_同姿冻结力学矩阵.npz", frozen_expected)
    for k, f in (("side", "sides"), ("area", "area"), ("local", "local"), ("world", "points"), ("b", "b")):
        assert np.array_equal(p[k], frozen[f]), (name, k)
    assert np.array_equal(p["eq"][:, :-1], frozen["Aeq"]) and np.all(p["eq"][:, -1] == 0)
    side, area = p["side"], p["area"]
    assert np.array_equal(side, np.repeat([0, 1], 720)) and np.count_nonzero(area > 0) == 1392
    right_material = np.r_[np.repeat((side == 1) & (area > 0), 3), False]
    strict = (p["lower"] == 0) & (p["upper"] == 0)
    zero_fixed = (z["lower"] == 0) & (z["upper"] == 0)
    assert np.array_equal(zero_fixed, strict | right_material) and not (strict & right_material).any()
    assert np.all(z["lower"] >= p["lower"]) and np.all(z["upper"] <= p["upper"])
    assert np.array_equal((z["lower"] != p["lower"]) | (z["upper"] != p["upper"]), right_material)
    assert np.all(xz[zero_fixed] == 0) and np.all(ez[zero_fixed] == 0) and np.all(xp[strict] == 0) and np.all(ep[strict] == 0)
    assert np.array_equal(csr(p)[-1].indices, np.arange(2162, 4320, 3))
    assert np.all(csr(p)[-1].data == 1) and p["u"][-1] == 0.99999998
    assert np.array_equal(p["lower"][-1:], [2e-7]) and p["upper"][-1] == 1
    assert np.array_equal(frozen["caps"], np.repeat([11.16, 10.], [8, 4]))
    return dict(equal_rows=6, common_work_rows=11552, transfer_work_rows=11553, work_bounds=4321,
                right_material_cells=int(right_material.sum() // 3), right_unfrozen_variables=int(right_material.sum()),
                changed_lower=int((z["lower"] != p["lower"]).sum()), changed_upper=int((z["upper"] != p["upper"]).sum()),
                always_zero=int(strict.sum()), zero_endpoint_fixed=int(zero_fixed.sum()), query_row_0=11552,
                query_upper_N=float(p["u"][-1]), frozen_matrix_sha256=frozen_sha, moment_origin_m=frozen["origin"].tolist())


def main():
    book = Inputs()
    for folder in ("", *PINNED_MANIFESTS, "C-P原预留槽正载查询", "C-P双足法向化简单次替代实案",
                   "C-Z法向化简单次替代LP", "D-Z原预留槽独立零载",
                   "D-Z关闭回交单次替代实案", "D-Z零LP归档补正与证据复核"):
        book.manifest(folder)
    for path in AUDITS:
        body, _ = book.read(path)
        assert KEY in body.decode("utf-8-sig") or (path.startswith("分析Agent1_D-P") and "0.9999999799954883" in body.decode("utf-8-sig")), path
    links = (
        "C-Z固定三列同键算术补正/C-Z固定三列_入口核验.json",
        "C-P固定比例0p4单次定姿回验/C-P定姿回验_入口核验.json",
        "D-Z同键零LP静力回验/D-Z静力回验_入口核验.json",
        "D-P同键零LP静力回验/D-P同键回验_入口核验.json",
    )
    for path in links:
        data, _ = book.js(path)
        book.linked(data, path)
    old_task = ("../../第六轮_任务书待联合审核/Paraxis_O7P7-N16_W0主动轴角窗敏感性_"
                "右足纵向落点可行域与准静态接载联合研究_A-D正式执行任务书_v1.0_待三方签批.md")
    book.read(old_task, "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF", "原三方签批")
    geometry, geom_sha = book.js("F1同姿质量与支承接口原量.json")
    static, _ = book.js("F1静力入口验收.json")
    assert geometry["pose_key"] == static["pose_key"] == KEY and static["fixed_pose_context"] == geom_sha
    assert geometry["mass"]["mass_kg"] == 15 and [f["distal_n16_package_kg"] for f in geometry["feet"]] == [.65, .65]
    assert geometry["fixed_wheel_gap_lower_m"] > 0
    ends = {label: endpoint(book, label, spec) for label, spec in SPEC.items()}
    cz, cp, dz, dp = (ends[label] for label in ("C-Z", "C-P", "D-Z", "D-P"))
    assert cp[5]["endpoint_C_Z_sha256"] == cz[0]["vector_sha256"] and cp[5]["ratio"] == .4
    book.read("C-Z法向化简单次替代LP/C-Z替代_原格序未校正向量.json", cz[5]["original_vector_sha256"], "C-Z 三列补正")
    book.read("C-P双足法向化简单次替代实案/替代C-P_补正向量与误差.json", cp[5]["endpoint_C_P_sha256"], "C-P 0.4 构造历史")
    d_z_input = "D-Z关闭回交单次替代实案/替代D-Z_求解原量_恢复前缀.json"
    recover, recovery_sha = book.js(d_z_input, dz[5]["input_sha256"], "D-Z 终版回验")
    evidence, _ = book.js("D-Z零LP归档补正与证据复核/原档证据及计数字段裁定.json")
    assert recovery_sha == dz[4]["original_vector_sha256"]
    assert dz[5]["archived_call_id"] == dz[4]["archived_call_id"] == evidence["call_id"]
    assert all(v is None for v in evidence["archived_raw_fields"].values())
    raw, raw_sha = book.js("D-P原预留槽独立正载/D-P_求解原量.json", dp[5]["source_raw_sha256"], "D-P 一次校正")
    old_bill, _ = book.js("D-P原预留槽独立正载/D-P_调用账.json")
    assert dp[4]["call_id"] == dp[5]["call_id"] == raw["call_id"] == old_bill["reserved"][0]["id"]
    assert raw["physical_key"] == KEY and raw["D_matrix_sha256"] == dp[0]["matrix_sha256"]
    assert raw["strict_solver_gate"]["passed"] and raw["native_counters"] == dict(ipm_nit=13, simplex_nit=0, crossover_nit=0)
    assert old_bill["calls"] == 1 and old_bill["technical_stop"] == "auxiliary serialization: HighsDebugLevel"
    assert dp[6]["arithmetic_corrections"] == 1 and old_bill["cumulative"] == dp[6]["cumulative"] == 12530
    assert cz[5]["correction"]["columns"] == [62, 230, 1241]
    backends = {name: bind_backend(book, name, ends[f"{name}-Z"], ends[f"{name}-P"], static["static_assets"][name])
                for name in ("C", "D")}
    assert backends["C"]["frozen_matrix_sha256"] != backends["D"]["frozen_matrix_sha256"]
    summary = dict(mode="read-only", physical_key=KEY, mass_kg=15., N16_per_foot_kg=.65,
                   wheel_gap_lower_m=geometry["fixed_wheel_gap_lower_m"], original_insets=static["guards"],
                   original_coordinate_conventions=static["coordinate_conventions"],
                   endpoints={k: v[0] for k, v in ends.items()}, matrix_relations=backends,
                   D_Z_archived_call_id=evidence["call_id"], D_Z_missing_counters=evidence["archived_raw_fields"],
                   D_P_archived_call_id=raw["call_id"], D_P_archived_raw_sha256=raw_sha,
                   D_P_original_stop=old_bill["technical_stop"], files_checked=len(book.files),
                   new_LP=0, new_roots=0, new_poses=0, arithmetic_corrections=0, full_vector_blends=0,
                   cumulative=12530, remaining=11470, execution_authorized=False)
    for path, value in (("F1双后端格力交接_只读预检.json", summary), ("F1双后端格力交接_依赖指纹.json", book.files)):
        if (OUT / path).is_file():
            assert json.loads((OUT / path).read_bytes()) == value, path
            continue
        with (OUT / path).open("x", encoding="utf8", newline="\n") as f:
            json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)
            f.write("\n")
    print("Read-only preflight passed.", summary["files_checked"], "files.", "LP=0, blends=0.")


if __name__ == "__main__":
    main()



