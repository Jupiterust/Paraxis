"""Selected ankle-cap trade-off points, reconstructed independently."""
from joint_core import *
from joint_verify import compare_power


def main():
    ledger=Ledger("verify","典型联合容量前沿")
    source=n.readl(HERE/"15kg限额内姿态重选.jsonl")
    out=[]
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for key,i in (("R4",0),("R5",1),("R6",1),("R7",0),("R7",1)):
            r=next(x for x in source if (x["seed"],x["i"])==(key,i))
            if not r.get("unconstrained_result",{}).get("accepted"):
                continue
            a=feet.copy();a[0,2]+=r["left_raise_m"]
            point=s.pose(des,sc,a,r["optimized_pose"],law,neutral)
            lev=13. if r["unconstrained_result"]["peak_Nm"]<=13. else 14.
            ans=fit_pressure(ledger,key+f"/{i}",point,des,law,cap=lev,zero=True,
                      abs_limits=r["ankle_caps"],basis="highs-ds",certificate=True)
            proof=compare_power(point,ans) if ans["accepted"] else None
            if proof is not None:
                assert proof["combined_peak_error_Nm"]<1e-6
            out.append(dict(seed=key,i=i,pose=r["optimized_pose"],leg_cap=lev,ankle_caps=r["ankle_caps"],
                            left_clearance_m=r["left_raise_m"],result=ans,virtual_work=proof))
    dump("典型踝轴上限联合前沿独立复核.json",out)
    print("tradeoff checks",[(r["seed"],r["result"]["status"],r["result"].get("peak_Nm")) for r in out],flush=True)


if __name__=="__main__":
    main()

