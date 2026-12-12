"""Read-only verification of the signed certificate artifacts and coverage topology."""
from collections import Counter
from pathlib import Path

import cert_data as d
from run_boxes import cover


def verify():
    assert d.TASK.stat().st_size==7890 and d.sha(d.TASK)==d.SEAL
    assert d.sha(d.SIGN)==d.SIGN_SEAL
    for p,sha in d.read(d.OUT/"冻结输入与签批指纹.json")["inputs"].items():
        assert d.sha(Path(p))==sha,p
    logs=d.journal()
    rec={r["id"]:r for r in logs}
    assert sorted(rec)==list(range(1,32))
    used=Counter(row["pack"] for row in logs)
    assert used=={"A":2,"B":1,"C":15,"D":13}
    for k,row in rec.items():
        assert row["depth"]<=16 and row["precision_bits"] in (53,128,256)
        if row["parent"] is not None:
            parent=rec[row["parent"]]
            a,b=parent["t"]
            assert a<=row["t"][0]<=row["t"][1]<=b
            if row["pack"]==parent["pack"]:
                assert row["depth"]==parent["depth"]+1
    for pack in ("A","B","C"):
        f=d.read(d.OUT/(pack+"_覆盖结论.json"))
        leaf=[rec[j] for j in f["closed_leaves"]]
        assert f["full"] and not f["unresolved"] and all(x["passed"] for x in leaf) and cover(leaf)
    q=d.read(d.OUT/"D_独立复核与公共边界.json")
    assert q["passed"] and q["endpoint_checked"]==[0.,.5]
    assert q["closed_internal_joins"]==[i/16 for i in range(1,8)]
    assert all(rec[id]["passed"] for id in q["evals"])
    assert rec[31]["passed"] and rec[31]["moment_abs_upper_Nm_about_CoM"]<=1e-6
    b=rec[3]
    assert b["actual_load"][1]["physical_side"]=="R"
    assert b["actual_load"][1]["derivative_N_per_t"][1]<0
    for k in ("normal_min_N","pressure_margin_min_N","friction_min_N"):
        assert b[k]["interval"][0]>0
    assert b["constant_zero_material_3axes"]==48
    ledger=d.read(d.OUT/"专项验收与双账.json")
    assert ledger["full_interval_pass"] and ledger["unresolved_intervals"]==[]
    assert ledger["optimization_calls"]==0 and ledger["cumulative_optimization"]==11931
    assert ledger["by_package"]==used and ledger["interval_total"]==31 and ledger["robot_promoted"]==0
    matrix=d.read(d.OUT/"逐约束闭区间覆盖矩阵.json")
    assert all(x["strict_verified"] and x["closed_cover"]==[0,.5] for x in matrix)
    manifest=d.OUT/"专项交付_SHA256.json"
    if manifest.is_file():
        assert all(d.sha(d.OUT/k)==x for k,x in d.read(manifest).items())
    print("Signed inputs and 31 interval records verified. A/B/C cover and D joins verified. Optimizer calls: 0.")


if __name__=="__main__":
    verify()
