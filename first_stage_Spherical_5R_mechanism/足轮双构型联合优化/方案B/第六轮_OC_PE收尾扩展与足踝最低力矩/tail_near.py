"""Spend the remaining local allowance on close thresholds and measurable headroom."""
from tail_core import *
from tail_run import xmirror

def go():
    fixed=read("左右四工况独立压力虚功复核.json")
    existing={(a["id"],a["event"],a["side"]):a for a in fixed if a["kind"]=="main" and a["passed"]}
    plan=[(id,"ground",side,kind) for id in ("O7P6","O6P7") for side in SIDES for kind in ("cold_limit","toward_neighbor")]
    # Holding extra structural capacity is a comparison, separate from the t optimum.
    plan.extend(("O7P7",e,side,"positive_leg_margin") for e,side in product(EV,SIDES))
    dump("临界补算种子与额度登记.json",dict(plans=plan,each_outer_at_most=40,trigger="ground near 16, and positive leg margin at passing point",
          explanation="Same pose box; 16 line checked in finite LP and again with independently rebuilt matrix."))
    log=Ledger("search","临界局部补算")
    vl=Ledger("verify","临界容量与裕量复核",basis="highs-ipm")
    prev=read("执行登记与输入指纹.json")
    seed={(q["event"],q["side"]):q["cap21"]["pose"] for q in prev["poses"]}
    out=[]
    with n.free_roll_model():
        for id,e,side,kind in plan:
            cfg=configs()[id];setup=c.case_setup(cfg)
            ss=existing[id,e,side]["fit"]["pose"]
            mate=existing["O7P7",e,side]["fit"]["pose"]
            initial=ss if kind in ("cold_limit","positive_leg_margin") else .55*np.asarray(ss)+.45*np.asarray(mate)
            leg=11.01 if kind=="positive_leg_margin" else CAP
            with log.at(id),vl.at(id):
                px,h=optimize(log,cfg,setup,e,side,initial,f"{id}/{e}/{side}/{kind}",maxiter=40,leg_limit=leg)
                result=pressure(log,cfg,setup,e,side,px,f"{id}/{e}/{side}/{kind}/finite")
                record=dict(id=id,event=e,side=side,source=kind,stage="targeted_recheck",outer=h,fit=result)
                emit("临界补算逐案.jsonl",record)
                if not result["accepted"]:continue
                incumbent=existing[id,e,side]["fit"]["pitch_capacity_Nm"]
                if kind!="positive_leg_margin" and result["pitch_capacity_Nm"]>=incumbent-1e-7:
                    continue
                val=pressure(vl,cfg,setup,e,side,px,f"{id}/{e}/{side}/{kind}/independent")
                if not val["accepted"]:continue
                st=setup_pose(cfg,setup,px,side,e)
                vw=c.compare_power(st,val)
                good=vw["combined_peak_error_Nm"]<1e-6 and abs(val["pitch_capacity_Nm"]-result["pitch_capacity_Nm"])<1e-6
                comp=dict(id=id,event=e,side=side,kind="margin_tradeoff" if kind=="positive_leg_margin" else "main",
                          passed=good,source=kind,work=vw,pose=px,fit=val,mirror_geometry=cr.mirror(
                            st,setup_pose(cfg,setup,xmirror(px),"L" if side=="R" else "R",e)))
                if good and comp["kind"]=="main":
                    exact=pressure(vl,cfg,setup,e,side,px,f"{id}/{e}/{side}/{kind}/explicit16",16.)
                    vd=c.compare_power(st,exact) if exact["accepted"] else None
                    out.append(dict(id=id,event=e,side=side,kind="16",pose=px,fit=exact,work=vd,
                         passed=bool(vd and vd["combined_peak_error_Nm"]<1e-6),source=kind))
                out.append(comp)
                print(id,e,side,kind,val["pitch_capacity_Nm"],val["peak_Nm"],good,flush=True)
    dump("临界容量与正腿矩裕量复核.json",out)
    print("local",log.count,vl.count,flush=True)

if __name__=="__main__":go()

