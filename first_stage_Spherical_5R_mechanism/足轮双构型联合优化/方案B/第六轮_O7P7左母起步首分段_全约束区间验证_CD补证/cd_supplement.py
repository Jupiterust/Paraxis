"""C/D supplement. Consume archived global H''; preserve the original proof tree."""
from collections import Counter, deque
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter
from types import FunctionType
import argparse
import csv
import json
import sys

import numpy as np

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
OLD=BASE/"第六轮_O7P7左母起步首分段_全约束区间验证"
sys.path.insert(0,str(OLD))
import cert_data as d
import packages as prior

iv=d.iv
SCOPE=[0.,0.5]
START=11931
ORIGINAL_COUNTS={"A":2,"B":1,"C":15,"D":13}
CAP={"C":65,"D":19}
AUTH=d.s.TASKS/"Paraxis_O7P7左母起步首分段全约束区间验证_v1.0_CD补证恢复执行记录.md"
AUTH_SHA="1045b675453f9874394bd2c051772b6b28b99aad6e1b3e7d4cc52d59119c504d"
FILE="补证区间评估.jsonl"
CHANNELS=("Fx","Fy","Fz","Mx_world","My_world","Mz_world","L_Fz","L_Roll_reaction")


def save(name,record):
    (OUT/name).write_text(json.dumps(d.s.old.norm(record),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def read_jsonl(path,**kwargs):
    return [json.loads(v,**kwargs) for v in path.read_text(encoding="utf-8-sig").splitlines()]


def logs():
    p=OUT/FILE
    return read_jsonl(p) if p.exists() else []


def table(name, records):
    keys=list(dict.fromkeys(k for row in records for k in row))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=keys)
        w.writeheader()
        for item in records:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in item.items()})


def signed_inputs():
    assert d.sha(AUTH)==AUTH_SHA and d.TASK.stat().st_size==7890
    assert d.sha(d.TASK)==d.SEAL and d.sha(d.SIGN)==d.SIGN_SEAL
    pins={str(p):d.sha(p) for p in (AUTH,d.TASK,d.SIGN,OLD/"专项交付_SHA256.json")}
    for filename,digest in d.read(OLD/"专项交付_SHA256.json").items():
        file=OLD/filename
        assert d.sha(file)==digest,filename
        pins[str(file)]=digest
    for file,digest in d.read(OLD/"冻结输入与签批指纹.json")["inputs"].items():
        assert d.sha(file)==digest,file
        pins[file]=digest
    org=d.read(OLD/"专项验收与双账.json")
    assert org["interval_total"]==31 and org["by_package"]==ORIGINAL_COUNTS
    assert org["cumulative_optimization"]==START and org["robot_promoted"]==0
    save("恢复执行与原始输入指纹.json",dict(authority_sha256=AUTH_SHA,authority=str(AUTH),inputs=pins,
        curve_scope=SCOPE,remainders_fixed_interpolation_endpoints=SCOPE,
        existing_calls=ORIGINAL_COUNTS,enclosure_extra_limits=CAP,numerical_precision_bits=[128,256],
        optimization_extra_limit=0,prior_optimization_count=START))


def load_old():
    path=OLD/"逐次区间评估.jsonl"
    rows=read_jsonl(path)
    assert [r["id"] for r in rows]==list(range(1,32))
    assert Counter(r["pack"] for r in rows)==ORIGINAL_COUNTS
    saved=rows[1]
    literal=read_jsonl(path,parse_float=Decimal)[1]
    assert saved["id"]==2 and saved["pack"]=="A" and saved["t"]==SCOPE
    assert saved["precision_bits"]==128 and saved["passed"] and len(literal["H_second"])==8
    assert saved["exact_constant_remainder_rows"]==[0,1,2,5]
    # Replay JSON both as the exact persisted decimal and its round-trip encoded
    # binary64. Hull both interpretations; neither can narrow the archived bound.
    archived=[]
    for (a,b),(l,r) in zip(literal["H_second"],saved["H_second"]):
        archived.append((min(Q(a),Q(l)),max(Q(b),Q(r))))
    leaves=d.read(OLD/"C_覆盖结论.json")["closed_leaves"]
    old_C=[rows[k-1] for k in leaves]
    assert len(old_C)==8 and covers(old_C)
    return rows,saved,archived,old_C


def covers(leaves):
    x=sorted(leaves,key=lambda v:v["t"])
    return bool(x) and x[0]["t"][0]==0. and x[-1]["t"][1]==.5 and all(
        a["t"][1]==b["t"][0] for a,b in zip(x,x[1:]))


def interval(a,b):
    return iv.mpf([d.ivf(a).a,d.ivf(b).b])


def factor_C(l,r):
    """Exact rational extrema at both ends and the stationary point if present."""
    a,b=Q(l),Q(r)
    q=lambda x:x*(x-Q(1,2))/2
    candidates=[q(a),q(b)]
    if a<=Q(1,4)<=b:
        candidates.append(q(Q(1,4)))
    return min(candidates),max(candidates)


def factor_D(l,r):
    """Independent square-distance bounds from q(t)=(t−1/4)^2/2−1/32."""
    a,b=Q(l)-Q(1,4),Q(r)-Q(1,4)
    near=Q(0) if a<=0<=b else min(abs(a),abs(b))
    far=max(abs(a),abs(b))
    return near**2/2-Q(1,32),far**2/2-Q(1,32)


def rational_pair(values):
    return [[x.numerator,x.denominator] for x in values]


def apply_old_transfer(dd,l,r,archived,factor):
    """Only replace the original unsound local H'' remainder inside transfer.
    Reuse unchanged certified load/mass, reaction, and secant interval code.
    """
    lo,hi=factor(l,r)
    q=interval(lo,hi)
    R=[interval(a,b)*q for a,b in archived]
    def validated_remainder(model,a,b):
        assert (a,b)==(l,r)
        h,forces=d.ends(model)
        return h,forces,R,None,None  # C propagation uses only end forces and R.
    bindings=dict(vars(prior),rem=validated_remainder)
    new_transfer=FunctionType(prior.transfer.__code__,bindings,"transfer_global_curvature")
    result=new_transfer(dd,l,r)
    result.update(interpolation_endpoints=SCOPE,H_second_source_id=2,H_second_source_t=SCOPE,
        q_exact=rational_pair((lo,hi)),q_enclosure=d.enclosure(q),includes_stationary_point=l<=.25<=r,
        R_global_curvature=prior.enclosures(R),R_channels=list(CHANNELS),
        passes_by_global_hessian_only=True)
    return result


def evaluate(pack,label,t,depth,bits,action,old_id=None,parent=None):
    records=logs()
    assert depth<=16 and len(records)<84 and sum(v["pack"]==pack for v in records)<CAP[pack]
    iv.prec=bits
    row=dict(id=32+len(records),pack=pack,label=label,t=list(t),depth=depth,precision_bits=bits,
             old_C_id=old_id,parent_supplement_id=parent,
             state_box="前序唯一闭环根 r∈[-0.02,0.02] rad、ψ∈[-0.75,0.75] rad，经消元")
    start=perf_counter()
    try:
        row.update(action())
    except (ValueError,ZeroDivisionError,AssertionError) as error:
        row.update(passed=False,error=repr(error))
    row["elapsed_s"]=perf_counter()-start
    with (OUT/FILE).open("a",encoding="utf-8") as f:
        f.write(json.dumps(d.s.old.norm(row),ensure_ascii=False)+"\n")
    print(row["id"],pack,label,row["t"],row.get("passed"),row.get("error",""),flush=True)
    return row


def phase_C(dd,archived,old_leaves):
    queue=deque((r["t"],r["depth"],r["id"],None) for r in old_leaves)
    certified=[]
    pending=[]
    while queue:
        t,depth,k,parent=queue.popleft()
        if sum(r["pack"]=="C" for r in logs())>=CAP["C"]:
            pending=[dict(t=t,reason="C 包余额耗尽",parent=parent)]
            pending.extend(dict(t=a,reason="C 包余额耗尽",parent=p) for a,_,_,p in queue)
            break
        l,r=t
        proof=evaluate("C","A2全段二阶导包络×本盒精确因子",t,depth,128,
              lambda:apply_old_transfer(dd,l,r,archived,factor_C),old_id=k,parent=parent)
        if proof["passed"]:
            certified.append(proof)
        elif depth<16:
            center=(l+r)/2
            queue.extend([([l,center],depth+1,k,proof["id"]),([center,r],depth+1,k,proof["id"])])
        else:
            pending.append(dict(t=t,reason="深度上限，传力界仍未收紧",parent=proof["id"]))
    return sorted(certified,key=lambda x:x["t"]),pending


def source_independent(dd,source,archived):
    # Recompute the *global* jet with increased precision, and audit the
    # archived outward bounds' containment and true interpolation nodes.
    jet=d.jmodel(dd["c"],0.,.5)
    h,ends=d.ends(dd)
    hx=[d.J.lift(q).dd for q in jet["H"]]
    archive=[interval(*x) for x in archived]
    assert all(v.a>=b.a and v.b<=b.b for v,b in zip(hx,archive))
    assert [x["t"] for x in dd["rep"]]==[0.,.5]
    assert dd["curve"]["t_domain"]==SCOPE
    assert source["exact_constant_remainder_rows"]==[0,1,2,5]
    assert all(hx[i]==iv.mpf(0) for i in (0,1,2,5))
    return dict(passed=True,H_second_archive_source_id=2,
        H_second_archive_t=SCOPE,H_second_archive_precision_bits=128,
        independently_recomputed_global_H_second=prior.enclosures(hx),
        archived_enclosure_contains_all_independent_components=True,
        interpolation_endpoints_verified=SCOPE,endpoint_expression_names=[z["name"] for z in dd["rep"]])


def comparable_ranges(row):
    items={}
    for a in row["per_leg"]:
        side=a["side"]
        for key,fld in (("Roll供矩","Roll_supply_Nm"),("Roll需求","signed_Roll_required_independent_direct_Nm"),
                        ("Roll残差","Roll_residual_certificate_Nm"),("Pitch","Pitch_Nm"),("Yaw","Yaw_reaction_on_CPE_Nm")):
            items[(side,key,"")]=a[fld]
        for label,values,keys in (("E力",a["E_wrench_force_N"],"XYZ"),
                                  ("E矩",a["E_wrench_moment_Nm"],"XYZ"),
                                  ("腿轴",a["legs_Nm"],range(1,5))):
            for k,value in zip(keys,values):
                items[(side,label,k)]=value
    return items


def phase_D(dd,archived,source,leaves,old_ids):
    provenance=evaluate("D","独立复核全段H二阶来源与实际插值端点",SCOPE,0,256,
               lambda:source_independent(dd,source,archived))
    proofs=[]
    missing=[]
    for node in leaves:
        if sum(x["pack"]=="D" for x in logs())>=CAP["D"]:
            missing.append(node["t"])
            continue
        l,r=node["t"]
        def replay():
            z=apply_old_transfer(dd,l,r,archived,factor_D)
            assert z["q_exact"]==node["q_exact"]
            for key,range1 in comparable_ranges(z).items():
                a,b=comparable_ranges(node)[key]
                assert range1[0]<=b and range1[1]>=a,(key,range1,a,b)
            z["stationary_rule_independent"]="q=(t−1/4)^2/2−1/32"
            z["matches_C_exact_factor"]=True
            z["C_ranges_overlap_D"]=True
            return z
        proof=evaluate("D","独立平方距离因子＋256位传力复评",node["t"],node["depth"],256,replay,
                 old_id=node["old_C_id"],parent=node["id"])
        proofs.append(proof)
    passed=provenance["passed"] and not missing and all(x["passed"] for x in proofs) and covers(proofs)
    boundaries=[a["t"][1] for a,b in zip(proofs,proofs[1:]) if a["t"][1]==b["t"][0]]
    save("D_独立复核与闭盒公共边界.json",dict(passed=passed,provenance_eval=provenance["id"],
         reviewed_box_ids=[r["id"] for r in proofs],reviewed_C_ids=[r["parent_supplement_id"] for r in proofs],
         shared_parameters=boundaries,original_interpolation_endpoints=SCOPE,
         shared_boundary_reason="相邻盒使用同一严格闭环根与同一冻结格力函数，所有叶盒的界含公共边界",
         missing_D_coverage=missing,closed_interval=SCOPE if passed else None))
    return passed,proofs,missing


def publish(old,leaves,pending,D_pass,proofs,d_missing):
    rs=[]
    factors=[]
    for block in leaves:
        original=old[block["old_C_id"]-1]
        renewed=comparable_ranges(block)
        former=comparable_ranges(original)
        independent=next((r for r in proofs if r["parent_supplement_id"]==block["id"]),None)
        factor=dict(old_C_id=original["id"],new_C_id=block["id"],new_D_id=independent["id"] if independent else None,
                     t=block["t"],full_H_second_A_eval=2,q_exact=block["q_exact"],q_interval=block["q_enclosure"],
                     includes_stationary_point=block["includes_stationary_point"])
        factors.append(factor)
        for key,new in renewed.items():
            side,typ,comp=key
            pair=dict(t=block["t"],old_C_id=original["id"],new_C_id=block["id"],
               new_D_id=factor["new_D_id"],side=side,quantity=typ,component=comp,
               old_bound=former[key],corrected_bound=new,
               independent_bound=comparable_ranges(independent)[key] if independent and independent["passed"] else None)
            pair["limit_Nm"]=11.16 if typ=="腿轴" else 16. if typ=="Pitch" else 1e-7 if typ=="Roll残差" else None
            if pair["limit_Nm"] is not None:
                # Conservative display of a lower margin for the corrected interval.
                pair["margin_Nm_lower"]=float(np.nextafter(float(Q(str(pair["limit_Nm"]))-max(abs(Q(x)) for x in new)),-np.inf))
            rs.append(pair)
    assert leaves
    peak=min((x for x in rs if x["quantity"]=="腿轴"),key=lambda x:x["margin_Nm_lower"])
    pitch=min((x for x in rs if x["quantity"]=="Pitch"),key=lambda x:x["margin_Nm_lower"])
    certified_cover=covers(leaves) and not pending
    table("新旧传力界及评估编号对照.csv",rs)
    table("C叶盒余项因子与证据索引.csv",factors)
    save("C_补证覆盖与最紧轴.json",dict(technical_coverage=certified_cover,C_approved_ids=[z["id"] for z in leaves],
         intervals=[z["t"] for z in leaves],unresolved=pending,worst_motor=peak,worst_pitch=pitch))
    used=Counter(row["pack"] for row in logs())
    total={k:ORIGINAL_COUNTS[k]+used[k] for k in ORIGINAL_COUNTS}
    assert sum(total.values())<=256
    save("补证验收与双账.json",dict(baseline_interval_used=31,additional_interval=sum(used.values()),
         original_ABC_D=ORIGINAL_COUNTS,added=dict(used),combined_ABC_D=total,combined_total=sum(total.values()),
         extra_caps=CAP,technical_CD_complete=certified_cover and D_pass,formal_acceptance="提交三方审核，待联合认定",
         new_optimization=0,cumulative_optimization=START,previous_robot_promotions=0,robot_promoted=0,
         unresolved_C=pending,unresolved_D=d_missing,max_absolute_torque_Nm=max(abs(x) for x in peak["corrected_bound"]),
         worst_motor=peak,stop="C/D 补证交三方联合审核"))
    print("C/D covered",certified_cover,D_pass,"limiting",peak,flush=True)


def main():
    assert not logs(),"补证账已存在，请在同级空白副本重算"
    signed_inputs()
    old,source,archived,initial=load_old()
    dd=d.prepare()
    save("A2全段二阶导来源.json",dict(archived_eval_id=2,scope=SCOPE,bits=128,
         intervals_as_archived=source["H_second"],
         decoded_conservative_ranges=[rational_pair(v) for v in archived],channels=CHANNELS,
         exact_original_parameter_domain=SCOPE,relation="全段二阶导界乘各 C 叶盒原插值因子，R 不取局部 H''"))
    leaves,unresolved=phase_C(dd,archived,initial)
    passD,review,d_missing=phase_D(dd,archived,source,leaves,initial)
    publish(old,leaves,unresolved,passD,review,d_missing)


if __name__=="__main__":
    main()
