"""Targeted residual comparison for the best 16-Nm geometry."""
from x_diag import *


def run():
    modes()
    ids=read("450代表点及选择理由.json")["ids"]
    id=ids[2]
    cfg=configs()[id]
    log=Ledger("diag","最佳代表余载局部复算")
    shots=[];raw=collect_current()
    source=[q for q in proof_group(raw,id,"remaining",16) if q["side"]=="R" and q["fit"]["accepted"]]
    if source:
        hit=min(source,key=lambda z:z["fit"]["unload_normal_N"])
        with n.free_roll_model(),log.at(id):
            setup=c.case_setup(cfg)
            x,h=optimize_partial(log,cfg,setup,"R",hit["pose"],iterations=42)
            for side in SIDES:
                pose=flip(x,side)
                fit=gd.check(log,f"{id}/{side}/reselected_residual",setup,cfg,"coupled16","remaining",side,pose,0.)
                shots.append(point_event(id,"remaining",side,"reselected_representative",16,pose,fit,h,source=hit["pose"]))
    dump("最佳代表16档限幅余载重选.json",shots)
    print("partial calls",log.count,[(z["side"],z["fit"]["status"],z["fit"].get("unload_normal_N")) for z in shots],flush=True)


if __name__=="__main__":run()

