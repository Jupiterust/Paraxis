"""Bounded three-wheel continuation probes and independent D checks."""
from co_run import *

def proposal(ctx,tr,s,bend):
    a,fr,_,_,_=edge.parameters(tr,"C1",s)
    h=.450+.100*s
    ds=h-a[5]
    st,v=flat_planar(ctx,tr,s,bend,(0,ds,0))
    if st is None:return st,v
    dx=float(np.clip(-np.mean(v["sole_offset_mm"][:,0])*.001,-.01999,.01999))
    st,v=anchor_at(ctx,tr,s,bend,(dx,ds,0))
    if st is not None:
        v["issues"]=aware_geom(ctx,st,v)(v,(0,2,3))
        if min(v["g_foot"])<-EPS:v["issues"].append("足板贯地")
        if v["wheels"][1]["contact_gap_m"]<=EPS:v["issues"].append("释放轮间隙无正下界")
    return st,v

def follow():
    ctx,tr,states,anchors=frozen()
    src=j(OUT/"B3_三轮初筛与卸载锚点.json")
    initial=states[0]
    assert src["release"][0]["zero_load"]["pass_"]
    init=dict(s=0.,g_foot=anchors[0]["foot_gap_m"],wheel=anchors[0]["wheel"],phase=anchors[0]["phase_rad"],key=anchors[0]["key"])
    accepted=[(initial,init)]
    fresh=[]
    # Six signed subdivision probes. Coordinate formulas do not require
    # iterative closure. Subsequent nodes retain the original C1 absolute bounds.
    for seq,(s,theta) in enumerate(zip((.00390625,.0078125,.01171875,.0166015625,.0234375,.03125),
                                      (.015,.030,.043,.053,.060,.062))):
        st,p=proposal(ctx,tr,s,theta)
        if st is None:
            fresh.append(p);continue
        p["diagnostic_support"]=analytic_support(ctx,st,"3")
        p["attempt"]="450种子出发的释放富余小步"
        if not p["issues"]:
            rr=loadtest(ctx,st,"3","B3",f"B3_释放后探针{seq + 1}")
            p["static"]=rr
            if rr["pass_"]:
                accepted.append((st,p))
        fresh.append(p)
        print("probe",p["s"],p["g_foot"],p["issues"],p.get("static",{}).get("pass_"),flush=True)
    arcs=[]
    phase={k:0. for k in RNAMES}
    max_components=0.
    for p,q in zip(accepted,accepted[1:]):
        rr=segment(ctx,p,q)
        for r in rr:
            if "rotor_rad" in r:
                phase[r["wheel"]]+=r["rotor_rad"]
                r["rotor_from_450_rad"]=phase[r["wheel"]]
                max_components=max(max_components,mx(r["slip_m"]))
            else:r["rotor_from_450_rad"]=None
        arcs.append(dict(a=p[1]["s"],b=q[1]["s"],phase={**phase,"WA-L":None},wheel=rr,
                         actual_contact_gap_end_m=[a["contact_gap_m"] for a in q[1]["wheels"]],
                         warning="WA-L经过定姿零载后才允许正隙。飞离后的自由轴相位未指定。"))
        q[1]["phase_from_start"]=arcs[-1]["phase"]
    most=accepted[-1]
    D=[]
    qstar=next(((ss,pp) for ss,pp in accepted[1:] if abs(pp["g_foot"][0])<=EPS),None)
    if qstar is not None:
        st,p=qstar
        pos=loadtest(ctx,st,"3","C3","C3_P同帧左足正载",kind="positive",wheel_floor=.01)
        zz=p.get("static")
        D.append(dict(qstar=p,zero=zz,positive=pos,linear="同一q、接触点和轮轴边界，逐格凸组合；P取0.01 N各轮保留子集"))
    if len(accepted)>1:
        ss,pp=most
        result=loadtest(ctx,ss,"3","D3","D3_三轮最小已查足隙独立复配",method="highs-ds")
        D.append(dict(s=pp["s"],replay=result,body=pp["body"],min_gap_m=pp["g_foot"][0]))
    independent=loadtest(ctx,states[0],"3","D3","D3_WA-L始端零载独立复配",method="highs-ds")
    row=dict(release_only="WA-L",total_new_probes=6,initial=init,probes=fresh,
             accepted=[q[1]["s"] for q in accepted],rolling=arcs,maximum_material_residual_m=max_components,
             end_s=most[1]["s"],end_left_gap_m=most[1]["g_foot"][0],
             co_touch=bool(qstar),C_open=bool(qstar),D=D,D_zero=independent,
             search_scope="原 C1 邻段平面三轮、固定水平轴、分带轮共轴；并未穷尽一般空间三轮。")
    save("BCD_三轮降足有限接续与复核.json",row)
    return row

if __name__=="__main__":follow()
