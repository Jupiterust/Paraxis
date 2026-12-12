"""Read-only integrity and C/D coverage check. No calls to an enclosure engine."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

import cd_supplement as c
from cd_supplement import d, OUT, OLD, AUTH


def verify():
    pins=d.read(OUT/"恢复执行与原始输入指纹.json")
    assert d.sha(AUTH)==pins["authority_sha256"]==c.AUTH_SHA
    for path,expected in pins["inputs"].items():
        assert d.sha(Path(path))==expected,path
    old,A2,archived,_=c.load_old()
    assert len(old)==31 and A2["t"]==[0.,.5] and A2["id"]==2
    a=c.logs()
    assert [x["id"] for x in a]==list(range(32,49))
    assert Counter(r["pack"] for r in a)=={"C":8,"D":9}
    assert all(r["passed"] and r["depth"]<=16 for r in a)
    targets={x["id"]:x for x in a}
    C=a[:8]
    D=a[9:]
    assert c.covers(C) and c.covers(D)
    assert a[8]["archived_enclosure_contains_all_independent_components"]
    for b,z in zip(C,D):
        l,r=b["t"]
        lo,hi=map(lambda p:Q(*p),b["q_exact"])
        assert (lo,hi)==c.factor_C(l,r)==c.factor_D(l,r)
        assert z["q_exact"]==b["q_exact"] and z["t"]==b["t"]
        assert targets[z["parent_supplement_id"]]["t"]==b["t"]
        assert old[b["old_C_id"]-1]["t"]==b["t"]
        assert Q(b["q_enclosure"][0])<=lo<=hi<=Q(b["q_enclosure"][1])
        assert b["H_second_source_t"]==z["H_second_source_t"]==[0.,.5]
        for (aa,bb),out in zip(archived,b["R_global_curvature"]):
            ex=[aa*lo,aa*hi,bb*lo,bb*hi]
            assert Q(out[0])<=min(ex) and max(ex)<=Q(out[1])
        for x in (b,z):
            for leg in x["per_leg"]:
                assert all(max(map(abs,v))<11.16 for v in leg["legs_Nm"])
                assert max(map(abs,leg["Pitch_Nm"]))<16
    q=d.read(OUT/"补证验收与双账.json")
    assert q["technical_CD_complete"] and not q["unresolved_C"] and not q["unresolved_D"]
    assert q["combined_total"]==48 and q["combined_ABC_D"]=={"A":2,"B":1,"C":23,"D":22}
    assert q["new_optimization"]==0 and q["cumulative_optimization"]==11931 and q["robot_promoted"]==0
    assert q["formal_acceptance"]=="提交三方审核，待联合认定"
    m=q["worst_motor"]
    assert m["side"]=="R" and m["component"]==1 and m["t"]==[0.,.0625]
    assert Q(m["margin_Nm_lower"])<=Q("11.16")-max(map(lambda x:abs(Q(x)),m["corrected_bound"]))
    manifest=OUT/"专项交付_SHA256.json"
    if manifest.is_file():
        for k,v in d.read(manifest).items():
            assert d.sha(OUT/k)==v,k
    print("Verified preserved 31 records, 17 new records, 8 exact factors, both covers, thresholds and ledgers.")


if __name__=="__main__":
    verify()
