"""Independent torque/pressure checks and the conditionally authorized path gate."""
from joint_core import *
from joint_fixed import compact_metrics
from joint_concepts import passive_law,combined_margin


def collect():
    return {mass:(n.readl(HERE/f"{mass:g}kg固定力矩联合网格.jsonl"),
                  n.readl(HERE/f"{mass:g}kg限额内姿态重选.jsonl")) for mass in (15.,14.,13.)}


def specs_for(wanted):
    vals=read("镜像被动轴参数.json")
    models=[np.asarray(vals["classic_paired_projection"]),
            np.asarray([r["x"] for r in vals["calibrated_details"]])]
    spec=next(z for z in CONCEPTS if z["id"]==wanted)
    return spec,models[spec["variant"]-1]


def fd_extra(st,hw):
    x=st["st"];q=x["q"]; body=x["gg"]["world_R"][0]
    Fx=n.chart_of(st)["rot"]; cg=np.asarray(hw["cg_components_m"])
    mass=np.array(list(hw["component_mass_kg"].values()))
    hip=x["hip"]
    offsets=cg-st["E"][:,None]
    def power(angles):
        local,norm,reg=m.m.leg_geometry(st["design"],angles)
        assert reg.all()
        xyz=local@body.T+hip[:,None]
        a=(xyz[:,3]-xyz[:,0])/st["design"].lengths[2]
        b=-norm@body.T
        flex=np.stack((a,b,np.cross(a,b)),axis=-1)@Fx.transpose(0,2,1)
        poses=xyz[:,3,None]+np.einsum("lij,laj->lai",flex,offsets)
        return -s.G*np.einsum("a,la->",mass,poses[:,:,2])
    eps=1e-6
    p=[]
    for i in range(8):
        j,k=divmod(i,4)
        dq=np.zeros((2,4));dq[j]=x["dec"][j].T[:,k]*eps
        p.append(-(power(q+dq.reshape(2,2,2))-power(q-dq.reshape(2,2,2)))/(2*eps))
    return np.asarray(p)


def compare_power(st,rec):
    old=fd_balance(st,rec)
    extra=fd_extra(st,rec["hardware"]) if rec.get("hardware") is not None else np.zeros(8)
    return dict(old,extra_hardware_FD_Nm=extra,
                combined_FD_Nm=old["net_fd_Nm"]+extra,
                combined_peak_error_Nm=float(abs(old["net_fd_Nm"]+extra-rec["torques_Nm"]).max()))


def candidates():
    for mass,(fixed,search) in collect().items():
        for x in fixed:
            if not x.get("accepted"):continue
            yield dict(origin="fixed",id=x["case"],mode="E0" if x["case"]=="E0" else "candidate",
                       event="raised" if x["case"]=="air" else "touch_or_loaded",
                       lift=x["lift_m"],pose=x["pose"],total=mass,leg_cap=x["leg_cap"],
                       axes=[x["roll_cap"],x["pitch_cap"]],result=x)
        for x in search:
            if x["disposition"]!="solved":continue
            for a in x.get("checks",[]):
                if not a.get("accepted"):continue
                yield dict(origin="refinement",id=f"{x['seed']}_{x['i']}",mode="candidate",
                           event="raised" if x["left_raise_m"] else "touch_or_loaded",
                           lift=x["left_raise_m"],pose=x["optimized_pose"],total=mass,leg_cap=a["leg_cap"],
                           axes=x["ankle_caps"],result=a)


def objective_keys(c):
    r=c["result"]
    return (r["foot_load_N"][0][2],r["peak_Nm"],r["pitch_abs_required_Nm"],r["roll_abs_required_Nm"],
            -r["margins"]["CoP_mm"],-r["margins"]["pressure_kPa"], -r["margins"]["active_deg"],
            -r["margins"]["theta_deg"],-r["margins"]["friction"])


def select_leaders(cases):
    decisions=[]
    for mass in (15.,14.,13.):
        for cap in CAPS:
            for event in ("touch_or_loaded","raised"):
                pool=[q for q in cases if q["total"]==mass and q["leg_cap"]==cap and q["mode"]!="E0" and q["event"]==event]
                if not pool:continue
                if event=="touch_or_loaded":
                    best=min(pool,key=objective_keys)
                    decisions.append(dict(best,reason="least known left normal; then lower peak"))
                else:
                    best=min(pool,key=lambda r:(r["result"]["peak_Nm"],r["result"]["pitch_abs_required_Nm"]))
                    decisions.append(dict(best,reason="lowest raised-left right-support peak"))
    return decisions


def verify():
    current=list(candidates())
    a=archive()
    concepts=n.readl(HERE/"四类足踝同参数验收逐案.jsonl")
    verified=[]
    ledger=Ledger("verify","独立有限承压和力矩")
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for j,item in enumerate(select_leaders(current)):
            zero=item["result"]["foot_load_N"][0][2]<=1e-5
            sample=dict(pose=item["pose"],lift_m=item["lift"])
            st=prepared(sample,des,sc,feet,law,neutral)
            fit=fit_pressure(ledger,f"{j}/{item['id']}",st,des,law,total=item["total"],cap=item["leg_cap"],
                    zero=zero,abs_limits=item["axes"],objective="peak" if zero else "left",
                    basis="highs-ds",certificate=True)
            z=dict(selection={k:v for k,v in item.items() if k!="result"},zero_left=zero,
                  original_peak=item["result"]["peak_Nm"],original_left_N=item["result"]["foot_load_N"][0][2],
                  result=fit,verification_scope="fresh pose and grid; independent dual simplex")
            if fit["accepted"]:
                z["virtual_work"]=compare_power(st,fit)
                z["accepted"]=z["virtual_work"]["combined_peak_error_Nm"]<1e-6
                z["headroom_N"]=float(fit["foot_load_N"][0][2])-z["original_left_N"]
            else:z["accepted"]=False
            verified.append(z)
        for spec0 in CONCEPTS:
            attempts=[x for x in concepts if x["concept"]==spec0["id"] and x.get("model_pass")]
            for stage,subset in (
                       ("E0",[x for x in attempts if x["stage"]=="E0" and x["total_kg"]==15. and x["leg_cap"]==11.16]),
                       ("E1",[x for x in attempts if x["contact_zero_required"]])):
                if not subset:continue
                if stage=="E1":
                    main=[q for q in subset if q["total_kg"]==15. and q["leg_cap"]==11.16]
                    winner=min(main or subset,key=lambda q:(-q["total_kg"],q["leg_cap"],q["peak_Nm"]))
                else:
                    winner=subset[0]
                spec,spr=specs_for(spec0["id"])
                st=prepared(winner,des,sc,feet,law,neutral)
                law_i=passive_law(st,spec,spr)
                fit=fit_pressure(ledger,"concept/"+spec["id"]+"/"+stage,st,des,law,cap=winner["leg_cap"],
                    total=winner["total_kg"],zero=stage=="E1",concept=spec,passive=law_i,abs_limits=spec["cap"],
                    min_initial=stage=="E0",basis="highs-ds",certificate=True)
                if fit["accepted"]:
                    proof=compare_power(st,fit)
                    combined=combined_margin(fit,spec)
                    accepted=proof["combined_peak_error_Nm"]<1e-6 and (combined is None or combined>=-1e-7)
                else:
                    proof=None;accepted=False
                verified.append(dict(concept=spec["id"],stage=stage,total=winner["total_kg"],leg_cap=winner["leg_cap"],
                      pose=winner["pose"],source=winner["stage"],result=fit,accepted=accepted,virtual_work=proof))
    main_codes=[x for x in verified if x.get("concept") and x["accepted"] and x["leg_cap"]==11.16 and x["total"]==15.]
    pairs=[key["id"] for key in CONCEPTS if {x["stage"] for x in main_codes if x["concept"]==key["id"]}=={"E0","E1"}]
    dump("独立复核与关口.json",dict(checks=verified,paired_models_15kg_11p16=pairs,can_start_path=bool(pairs),
           main_E1_ideal_witness=any(q.get("accepted") and q.get("zero_left") and
            q["selection"]["total"]==15. and q["selection"]["leg_cap"]==11.16 for q in verified),
           note="one independent batch; when paired gate closed, no 17/33-node solves"))
    print("independent calls",ledger.count,"paired main models",pairs,flush=True)


if __name__=="__main__":
    verify()

