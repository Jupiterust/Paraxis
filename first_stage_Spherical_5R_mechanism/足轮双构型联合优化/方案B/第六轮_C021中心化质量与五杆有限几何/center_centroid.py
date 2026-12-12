"""One mass component and one coordinate at a time, then matched reselect."""
import argparse
from center_core import *
from center_search import optimize_zero,optimize_partial
from center_select import data,best_cases

def placements():
    seq=[("baseline",ZERO)]
    for key,i in (("battery_x",0),("battery_z",2),("body_x",3),("body_z",5)):
        for delta in (-20.,20.):
            pos=[0.]*6;pos[i]=delta
            seq.append((key+("_pos" if delta>0 else "_neg"),tuple(pos)))
    return seq


def reference_to_check(cfg,things):
    book=read("执行登记与输入指纹.json")["seeds"]
    ref={}
    for event in ("ground","air","remaining"):
        ref[event]={z["support"]:z for z in things["best"][event]}
        if len(ref[event])==2:continue
        name={"ground":"ground","air":"air_refined","remaining":"partial"}[event]
        row=book[name]
        for side in ("L","R"):
            if side not in ref[event]:
                ref[event][side]=dict(pose=np.asarray(row["pose"])*(BODY_MIRROR if side=="L" else 1.),
                              raise_m=row["lift"],support=side,event=event,trial="same_archive_seed_no_prior_witness")
    return ref


def evaluate(ledger,cfg,setup,ref,event,side,label,P,pose_override=None,outer=None):
    des,sc,feet,law,nt=setup
    r=ref[event][side]
    body=r["pose"] if pose_override is None else pose_override
    st=pose_at(cfg,des,sc,feet,law,nt,body,side,r["raise_m"],P)
    q=assess(ledger,f"{cfg['id']}/{label}/{event}/{side}",st,des,law,side,r["raise_m"],
                zero=event!="remaining",cap=CAP if event=="remaining" else 100.,
                objective="left" if event=="remaining" else "peak")
    return dict(id=cfg["id"],event=event,side=side,position=label,shift_mm=P,
                origin_trial=r["trial"],pose=body,reselected=pose_override is not None,outer=outer,outcome=q)


def stage_fixed():
    log=Ledger("centroid","八个单轴质量位移")
    d0=read("C_D代表几何登记.json")
    cases=best_cases(data())
    with n.free_roll_model():
        for key in d0["variants"]:
            with log.in_variant(key):
                cfg=cases[key]["config"]
                setup=case_setup(cfg)
                ref=reference_to_check(cfg,cases[key])
                for label,P in placements():
                    for event in ("remaining","ground","air"):
                        for side in ("R","L"):
                            q=evaluate(log,cfg,setup,ref,event,side,label,P)
                            emit("C质量位移同姿态.jsonl",q)
            print(key,"centroid fixed trials, calls",log.count,flush=True)


def signed_summary(x,nominal,event):
    dic=x["outcome"]
    ref=nominal["outcome"] if nominal else {}
    return None if not dic["accepted"] or not ref.get("accepted") else (
        dic["unload_normal_N"]-ref["unload_normal_N"] if event=="remaining" else dic["peak_Nm"]-ref["peak_Nm"])


def stage_reselect():
    log=Ledger("centroid","最大影响同档姿态重选")
    d0=read("C_D代表几何登记.json")
    cases=best_cases(data())
    records=n.readl(HERE/"C质量位移同姿态.jsonl")
    pairs={(x["id"],x["event"],x["side"]):x for x in records if x["position"]=="baseline"}
    effect=[]
    for x in records:
        x["delta_fixed"]=signed_summary(x,pairs.get((x["id"],x["event"],x["side"])),x["event"])
        effect.append(x)
    ratings=[]
    for label,P in placements()[1:]:
        q=[v for v in effect if v["position"]==label and v["event"]=="remaining" and v["delta_fixed"] is not None]
        if q:
            ratings.append((float(max(abs(x["delta_fixed"]) for x in q)),label,P))
    if ratings:
        z,label,P=max(ratings)
        dump("C重选档位登记.json",dict(criterion="largest absolute same-pose remaining unloading change across valid representatives",
              chosen=label,shifts_mm=P,previous_effect_N=z,rounds=1,event="remaining",affected_geometries=d0["variants"]))
        with n.free_roll_model():
            for key in d0["variants"]:
                with log.in_variant(key):
                    cfg=cases[key]["config"]
                    setup=case_setup(cfg)
                    ref=reference_to_check(cfg,cases[key])
                    for side in ("R","L"):
                        seed=ref["remaining"][side]["pose"]
                        fixed=next(x["outcome"] for x in records if
                                   (x["id"],x["side"],x["event"],x["position"])==(key,side,"remaining",label))
                        x,trace=optimize_partial(log,cfg,setup,side,np.asarray(seed),f"{key}/{label}/{side}/reselect",32,P,fixed)
                        v=evaluate(log,cfg,setup,ref,"remaining",side,label,P,x,trace)
                        later=signed_summary(v,dict(outcome=fixed),"remaining")
                        v["reselect_given_fixed_delta_N"]=later
                        emit("C质量位移后重选.jsonl",v)
                print(key,label,"reselected",flush=True)
    else:
        dump("C重选档位登记.json",dict(chosen=None,reason="no valid paired fixed shifts for remaining"))

    combined=effect+n.readl(HERE/"C质量位移后重选.jsonl")
    tab("C质心位移独立对照.csv",[
        dict(geometry=x["id"],event=x["event"],support=x["side"],layout=x["position"],translation=x["shift_mm"],
             reselected=x["reselected"],status=x["outcome"]["status"],accepted=x["outcome"]["accepted"],
             delta_of_same_pose=x.get("delta_fixed"),delta_reselection_N=x.get("reselect_given_fixed_delta_N"),
             remaining_N=x["outcome"].get("unload_normal_N"),peak_Nm=x["outcome"].get("peak_Nm"),
             whole_CG_m=x["outcome"].get("cg_m"),
             body_fixed_CG_y_m=x["outcome"].get("mass_model",{}).get("fixed_body_com_y_m"))
        for x in combined])


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=("fixed","reselect"))
    (stage_fixed if ap.parse_args().stage=="fixed" else stage_reselect)()

