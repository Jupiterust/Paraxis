"""D: independently reconstruct the tested slots, source landmarks, and axle signs."""
from co_follow import *

def phase_readback():
    ctx,tr,states,anc=frozen()
    d=j(OUT/"BCD_三轮降足有限接续与复核.json")
    init=d["initial"]
    seq=[(states[0],init)]
    for p in d["probes"]:
        if not p.get("static",{}).get("pass_"):continue
        st,g=anchor_at(ctx,tr,p["s"],p["bend_rad"],p["body_delta"])
        assert mx(st["stance"]-np.asarray(p["sole_xyz"]))<1e-10
        seq.append((st,p))
    # Rebuild each exact-height anchor and each phase integral. In the planar
    # family, station-to-station relative angle also has a closed end-point form.
    rr=[]
    summ={w:0. for w in RNAMES if w!="WA-L"}
    largest=0.
    for a,b in zip(seq,seq[1:]):
        rs=segment(ctx,a,b)
        for r in rs:
            if "rotor_rad" in r:
                summ[r["wheel"]]+=r["rotor_rad"]
                largest=max(largest,mx(r["slip_m"]))
                r["phase_from_450_rad"]=summ[r["wheel"]]
                r["contact_material_eq_m"]=r["slip_m"]
            else:
                r["phase_from_450_rad"]=None
        rr.append(dict(a=a[1]["s"],b=b[1]["s"],wheel=rs,material_closed=bool(all(
                       mx(w["slip_m"])<=1e-6 for w in rs if "slip_m" in w))))
        b[1]["phase_from_start"]={**summ,"WA-L":None}
    whole=segment(ctx,seq[0],seq[-1])
    for q in whole:
        if q["wheel"]!="WA-L":
            q["phase_from_450_rad"]=summ[q["wheel"]]
            q["phase_telescoping_error_rad"]=abs(summ[q["wheel"]]-q["rotor_rad"])
    assert largest<=1e-6 and max(q.get("phase_telescoping_error_rad",0.) for q in whole)<1e-9
    st,minp=seq[-1]
    A=analytic_support(ctx,st,"3")
    one=load_problem(ctx,st,"3")
    E0=j(OUT/"B3_三轮初筛与卸载锚点.json")["release"][0]
    oldforces=j(OUT/"同帧"/(minp["static"]["key"]+".json"))["witness"]
    newkey=d["D"][0]["replay"]["key"]
    newforces=j(OUT/"同帧"/(newkey+".json"))["witness"]
    new=oldforces["metrics"]["torque"]
    right=newforces["metrics"]["torque"]
    f_z=np.asarray([k["resultant_N"][2] for k in newforces["all_wheels"]])
    f_old=np.asarray([k["resultant_N"][2] for k in oldforces["all_wheels"]])
    checked=bool(mx(np.asarray(new)-right)<1e-6 and newforces["pass_"] and d["D"][0]["replay"]["pass_"])
    d["rolling"]=rr
    d["maximum_material_residual_m"]=largest
    d["whole_planar_phase"]=whole
    d["D_postprocessing"]=dict(checked=checked,s=minp["s"],phase_difference_rad=max(q.get("phase_telescoping_error_rad",0.) for q in whole),
           B_C_D_no_co_touch=True,toes_g_min_m=minp["g_foot"][0],independent_joint_difference_Nm=mx(np.array(new)-right),
           force_versions=[f_old,f_z],condition_latency="轮地模型为理想静力；WA-L飞离后相位确实未定义",
           verified_start_E0_key=E0["anchor"],pressure_meta="双足空中，足底全格明确为零",
           maximum_dimension_match_m=mx(np.asarray(minp["g_foot"])-newforces["metrics"]["foot_gaps_m"]))
    save("BCD_三轮降足有限接续与复核.json",d)
    print("D",checked,largest,mx(np.array(new)-right),d["end_left_gap_m"])
if __name__=="__main__":phase_readback()
