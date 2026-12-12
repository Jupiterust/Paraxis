"""Independent counterpart for a mass-layout reselect with one missing side."""
from center_centroid import *


def run():
    out=n.readl(HERE/"C质量位移后重选.jsonl")
    fixed=n.readl(HERE/"C质量位移同姿态.jsonl")
    calc=best_cases(data())
    log=Ledger("centroid","同档镜像补证")
    result=[]
    with n.free_roll_model():
        for r in out:
            if r["outcome"]["accepted"]:continue
            alt=next((a for a in out if a["id"]==r["id"] and a["position"]==r["position"]
                       and a["side"]!=r["side"] and a["outcome"]["accepted"]),None)
            if alt is None:continue
            with log.in_variant(r["id"]):
                cfg=calc[r["id"]]["config"]
                setup=case_setup(cfg)
                ref=reference_to_check(cfg,calc[r["id"]])
                selected=np.asarray(alt["pose"])*BODY_MIRROR
                q=evaluate(log,cfg,setup,ref,r["event"],r["side"],r["position"],r["shift_mm"],selected,
                    outer=dict(source="mirror of accepted same-layout reselect; no extra objective or iteration",
                               supports=alt["side"],before=r["outcome"]["status"]))
                f0=next(k for k in fixed if k["id"]==r["id"] and k["position"]==r["position"]
                          and k["side"]==r["side"] and k["event"]==r["event"])
                q["reselect_given_fixed_delta_N"]=signed_summary(q,f0,r["event"])
                result.append(q)
    dump("C重选镜像补证.json",result)
    print("C mirrored reselect",log.count,[(v["id"],v["side"],v["outcome"]["status"],v["outcome"].get("unload_normal_N")) for v in result],flush=True)


if __name__=="__main__":run()

