"""Read-only across source ledgers and evaluate the equivalent minimax certificate."""
import csv
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path

P=Path(__file__).resolve().parent

def j(name):
    return json.loads((P/name).read_text(encoding="utf-8-sig"))

def c(name):
    with (P/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def main():
    A=c("A_逐帧踝角载荷与力矩.csv")
    data=j("C_共用规律冲突与缺口证书.json")
    independent=j("D_独立冲突复核.json")
    state=j("阶段验收与总账.json")
    assert len(A)==72 and all(max(json.loads(x["old_vs_new_max"]).values())<=1.e-6 for x in A)
    cvals=[]
    optimum=data["upper"]["min_gap_Nm"]
    bp,kp=data["upper"]["params"][1],data["upper"]["params"][3]
    ref=data["ref_rad"][1]
    for raw in A:
        q=json.loads(raw["local_mirror_RP_deg"])
        tau=json.loads(raw["required_mirror_RP_Nm"])
        law=[0.,bp-kp*(math.radians(q[1])-ref)]
        r=[a-b for a,b in zip(law,tau)]
        assert max(abs(v) for v in r)<optimum+1.e-7 and abs(law[1])<16.
        cvals.append(dict(frame_id=raw["frame_id"],physical_leg=raw["physical_leg"],
            mirror_Roll_deg=q[0],mirror_Pitch_deg=q[1],archive_required_Roll_Nm=tau[0],archive_required_Pitch_Nm=tau[1],
            test_Roll_Nm=law[0],test_Pitch_Nm=law[1],signed_gap_Roll_Nm=r[0],signed_gap_Pitch_Nm=r[1],
            is_exact_balance=False,meaning="仅用于达到最小缺矩上界；原配载力不改变"))
    assert abs(max(abs(v[k]) for v in cvals for k in ("signed_gap_Roll_Nm","signed_gap_Pitch_Nm"))-optimum)<1.e-7
    with (P/"C_等价最小缺矩见证.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(cvals[0]));w.writeheader();w.writerows(cvals)
    assert abs(independent["dual_simplex_gap_Nm"]-optimum)<1.e-7
    assert state["used"]==337 and state["cumulative"]==11644
    assert state["by_package"]==dict(A=0,B=240,C=77,D=20)
    assert state["B_solved_directions"]==240 and len(c("B_四维联合边界与支持面.csv"))==240
    assert state["C_free_exact_pass_count"]==0 and len(c("C_自由与松弛规律逐帧检验.csv"))==36
    assert len(c("D_零载重力与所需保持矩.csv"))==4
    src=(P/"Paraxis_O7P7水平足板第三阶段足踝力矩需求与被动可行性结项报告.md").read_text(encoding="utf-8-sig")
    refs=re.findall(r"\]\(([^)]+)\)",src)
    assert all((P/r).exists() for r in refs),[r for r in refs if not (P/r).exists()]
    final={v.relative_to(P).as_posix():hashlib.sha256(v.read_bytes()).hexdigest()
            for v in sorted(P.rglob("*")) if v.is_file() and v.name!="阶段交付_SHA256.json" and "__pycache__" not in v.parts}
    (P/"阶段交付_SHA256.json").write_text(json.dumps(final,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    assert all(hashlib.sha256((P/k).read_bytes()).hexdigest()==v for k,v in final.items())
    print("checked",len(A),len(refs),len(final),"fixed exact minimax",optimum)

if __name__=="__main__":
    main()

