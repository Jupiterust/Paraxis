"""Read-only acceptance check. Does not add interval or optimization evaluations."""
from collections import Counter
from pathlib import Path
import json

import numpy as np

from inputs import OUT,HIST,START,CAP,LEDGER,digest,f,rows


def verify():
    for fn,h in f.read(OUT/"冻结输入指纹.json")["SHA256"].items():
        assert digest(Path(fn))==h,fn
    first=f.read(OUT/"关口一闭环证书及公共端点.json")
    second=f.read(OUT/"关口二严格根传力目标端点冲突.json")
    third=f.read(OUT/"两关独立符号与端点复算.json")
    contact=f.read(OUT/"端点格975精确反证及历史回放.json")
    with np.load(HIST/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as z:
        assert z["000_L_times"][:2].tolist()==[0.,.5]
        v=float(z["000_L_anchors"][0,975,2])
        assert z["000_L_material_id"][975]==975 and float(z["000_L_capacity_N"][975])==2.
        assert v.hex()==contact["zero_endpoint"]["hex"]=="-0x1.6d0023ed77c59p-43"
        assert list(v.as_integer_ratio())==contact["zero_endpoint"]["ratio_integer"]
        assert v<0 and contact["archive_numeric_unchanged"]
        assert float(z["000_L_targets"][1,7]).hex()==second["results"][-1]["archived_H_leftRoll_hex"]
    assert first["certified"] and first["unresolved"]==[]
    box=first["boxes"][0]
    assert box["t"]==[0.,.5] and box["accepted"]
    assert all(z["roll_root_interior"] and z["yaw_exact_rad"]==0 for z in box["legs"])
    assert all(x["same_root"] for x in first["endpoint_joins"])
    assert second["entered"] and not second["passed"] and not second["third_gate_entered"]
    assert all(x["branch_H_leftRoll_minus_archive_Nm"][1]<0. for x in second["results"])
    assert all(x["strict_branch_candidate_force_jump_infty_lower_N"]>0. for x in second["results"])
    assert third[1]["results"]["H7_required_not_stored"] and third[1]["results"]["encoded_K_full_column_rank"]
    audit=rows(LEDGER)
    assert [x["id"] for x in audit]==list(range(1,len(audit)+1))
    assert Counter(x["gate"] for x in audit)=={1:4,2:4}
    assert all(x["depth"]<=16 and x["precision_bit"] in (53,128,256) for x in audit)
    book=f.read(OUT/"专项验收与总账.json")
    assert book["cumulative_solver"]==START and book["new_contact_solves"]==0
    assert book["gate_counts"]=={"1":4,"2":4,"3":0}
    print("Verified signed inputs, 8 enclosure records, both endpoints, two independent signs and 0 new solves.")


if __name__=="__main__":
    verify()
