"""Summarize fair matched search, preregister only evidence-backed combinations."""
import argparse
from itertools import combinations
from center_core import *


def data():
    return n.readl(HERE/"B单变量逐案.jsonl")+n.readl(HERE/"B组合逐案.jsonl")


def best_cases(records):
    variants={}
    for e0 in (r for r in records if r["phase"]=="E0"):
        cfg=e0["config"]
        ids=cfg["id"]
        e1=[x for x in records if x["phase"]=="E1" and x["name"]==ids]
        best={}
        stats={}
        for phase in ("remaining","ground","air"):
            q=[x for x in e1 if x["event"]==phase and x["record"]["accepted"]]
            s2=[]
            selector=lambda x: x["record"]["unload_normal_N"] if phase=="remaining" else x["record"]["peak_Nm"]
            for side in ("R","L"):
                y=[x for x in q if x["support"]==side]
                if not y:continue
                if phase=="remaining":
                    y.sort(key=lambda r:(selector(r),r["record"]["peak_Nm"]))
                else:
                    y.sort(key=selector)
                s2.append(y[0])
            best[phase]=s2
            if len(s2)==2:
                stats[phase]=dict(worse=max(selector(z) for z in s2),delta_R_minus_L=selector(s2[0])-selector(s2[1]))
            else:stats[phase]=dict(worse=None,delta_R_minus_L=None)
        dims=cfg["independent_mm"]
        variants[ids]=dict(config=cfg,neutral=e0,best=best,stats=stats,dimension_mm=dims,
                rot_bound_warning=bool(dims["OD"]<150.),
                n_endpoint_results=len(e1),n_valid_results=sum(x["record"]["accepted"] for x in e1))
    return variants


def full(item):
    return all(k["worse"] is not None for k in item["stats"].values()) and item["neutral"]["accepted"]


def get_values(item):
    g=item["stats"]
    return [g["remaining"]["worse"],g["ground"]["worse"],g["air"]["worse"]]


def margins(item,phase="ground"):
    rr=[r["record"] for r in item["best"][phase]]
    if len(rr)!=2:return None
    ma=[w["margins"] for w in rr]
    pitch=max(max(abs(np.asarray(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1])) for x in rr)
    roll=max(max(abs(np.asarray(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,0])) for x in rr)
    return dict(pitch_abs_Nm=pitch,roll_abs_Nm=roll,
             cop_mm=min(z["CoP_mm"] for z in ma),pressure_kPa=min(z["pressure_kPa"] for z in ma),
             theta_deg=min(z["theta_deg"] for z in ma),motor_deg=min(z["active_deg"] for z in ma),
             friction=min(z["friction"] for z in ma))


def compare_pool(cases):
    base=cases["C021"]
    vecB=get_values(base)
    return [dict(name=k,config=x["config"],geo_e0=x["neutral"]["accepted"],
                 benefit_residual_N=None if x["stats"]["remaining"]["worse"] is None else vecB[0]-x["stats"]["remaining"]["worse"],
                 benefit_ground_Nm=None if x["stats"]["ground"]["worse"] is None else vecB[1]-x["stats"]["ground"]["worse"],
                 benefit_air_Nm=None if x["stats"]["air"]["worse"] is None else vecB[2]-x["stats"]["air"]["worse"],
                 eta=margins(x),amount=get_values(x)) for k,x in cases.items() if k!="C021"]


def select_combos():
    cases=best_cases(data())
    assert len(cases)==11 and full(cases["C021"])
    assert all(x["n_endpoint_results"]>=20 for x in cases.values())
    compare=compare_pool(cases)
    diverse=[x for x in compare if x["eta"] and x["geo_e0"] and x["benefit_residual_N"] is not None and
             (x["benefit_residual_N"]>.075 or x["benefit_ground_Nm"]>.06 or x["benefit_air_Nm"]>.06)]
    mixes=list((a,b) for a,b in combinations(diverse,2)
               if set(a["config"]["modifications"]).isdisjoint(b["config"]["modifications"]))
    chosen=[]
    if mixes:
        gain=max(mixes,key=lambda xy:(sum(q["benefit_residual_N"] for q in xy),
                  sum(q["benefit_ground_Nm"] for q in xy),sum(q["benefit_air_Nm"] for q in xy)))
        mods={k:v for z in gain for k,v in z["config"]["modifications"].items()}
        chosen.append(dict(config=geometry_cfg("组合1",mods),singles=gain,
                      criterion="largest combined independent worse-side unloading improvement; compare separate pitches and wheel geometry afterwards"))
        allowed=[xy for xy in mixes if set(q["name"] for q in xy)!=set(q["name"] for q in gain)
                  and sum(q["benefit_residual_N"] for q in xy)>.10]
        if allowed:
            alternate=max(allowed,key=lambda xy:(-max(q["eta"]["pitch_abs_Nm"] for q in xy),
                    min(q["eta"]["cop_mm"] for q in xy),sum(q["benefit_ground_Nm"] for q in xy)))
            mods={k:v for z in alternate for k,v in z["config"]["modifications"].items()}
            chosen.append(dict(config=geometry_cfg("组合2",mods),singles=alternate,
                criterion="lower worst pitch demand among supported beneficial directions, followed by CoP margin"))
    dump("B组合选择登记.json",dict(baseline=get_values(cases["C021"]),single_factor=compare,
          count=len(chosen),chosen=chosen,time=datetime.now().astimezone().isoformat(timespec="seconds")))
    print("combinations",[(x["config"]["id"],x["config"]["modifications"]) for x in chosen],flush=True)


def select_detailed():
    variants=best_cases(data())
    feasible=[x for x in compare_pool(variants) if x["eta"] and x["geo_e0"] and None not in x["amount"]]
    ordered=sorted(feasible,key=lambda r:(round(r["amount"][0],5),r["amount"][1],r["amount"][2]))
    structural=[]
    if ordered:
        structural.append(ordered[0]["name"])
        diff=[x for x in ordered if x["name"] not in structural and
          (x["benefit_residual_N"]>.075 or x["benefit_ground_Nm"]>.06 or x["benefit_air_Nm"]>.06)]
        if diff:
            structural.append(min(diff,key=lambda x:(x["eta"]["pitch_abs_Nm"],x["amount"][0],x["amount"][1]))["name"])
    select=["C021",*structural]
    pareto_recheck=["C021",*[q["name"] for q in ordered]]
    dump("C_D代表几何登记.json",dict(variants=select,rank_to_verify=pareto_recheck,
            reasoning="baseline, best worst-side unloading, different geometry with lower ankle holding if available",
            timestamps=datetime.now().astimezone().isoformat(timespec="seconds"),
            centroid_plan=["base same pose, then eight signed single shifts for both sides and key event conditions",
                           "choose highest-magnitude simultaneous comparison using common offsets once the fixed results are saved"],
            terminal_plan="same branch; 450 mm horizontal flat foot then deterministic pitch-only proxy controls"))
    print("detailed geometry",select,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("step",choices=("combine","detailed"))
    (select_combos if cli.parse_args().step=="combine" else select_detailed)()


