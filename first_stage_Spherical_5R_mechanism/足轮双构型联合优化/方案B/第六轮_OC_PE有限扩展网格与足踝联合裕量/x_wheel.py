"""Select representative wheel endpoints; compare per-foot stow and wheel support."""
from x_core import *


def values():
    x=read("九点正式独立验收.json")["points"]
    raw=lines("联合档位逐姿态证据.jsonl")
    final=read("联合门槛通过及调用停点.json")
    proof=lines("联合档位独立复核.jsonl")
    rep={}
    for id,z in x.items():
        if id==BASE_ID or not any(z[e]["formal_both"] for e in EV):continue
        diag={}
        for e in EV:
            selected=[]
            for side in SIDES:
                for tier in (16,21):
                    pool=[q for q in raw if (q["id"],q["event"],q["side"],q["pitch_cap_Nm"])==(id,e,side,tier) and q["fit"]["accepted"]]
                    selected.append(min(pool,key=lambda r:peak(r["fit"]),default=None))
            frames=[q for q in selected[::2] if q]
            if len(frames)==2:
                diag[e]=dict(tier=16,peak=max(peak(q["fit"]) for q in frames),
                             pitch=max(float(abs(np.asarray(q["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()) for q in frames),
                             roll=max(float(abs(np.asarray(q["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,0]).max()) for q in frames))
            else:
                frames=[q for q in selected[1::2] if q]
                if len(frames)==2:
                    diag[e]=dict(tier=21,peak=max(peak(q["fit"]) for q in frames),
                                 pitch=max(float(abs(np.asarray(q["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()) for q in frames),
                                 roll=max(float(abs(np.asarray(q["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,0]).max()) for q in frames))
        rep[id]=dict(trial=id,formal=[e for e in EV if z[e]["formal_both"]],
            pass16=[e for i,e,t in final["passing"] if i==id and t==16],capacity=diag,
            selected_support_poses={e:[z[e]["proof_"+side]["pose"] for side in SIDES if z[e]["proof_"+side]] for e in EV},
            verified_independent=[(r["event"],r["side"]) for r in proof if r["id"]==id and r["independent_accept"]])
    return rep


def find_reps():
    source=values();cs=configs(); ranks={};geometric={}
    with n.free_roll_model():
        for id in source:
            des,sc,_,law,nt=c.case_setup(cs[id])
            roots=cw.flat_geometry_roots(des,sc,law,nt)
            if roots:
                state=cw.reconstruct_state(roots[0]["s"],des)
                geometric[id]=dict(root=roots[0]["root"],proxy=cw.geometric_proxy(state,des)["min_sole_proxy_mm"],
                                   horizontal_body=state["body"],q=roots[0]["forward_q_rad"])
    for id,q in source.items():
        c0=q["capacity"]
        covered=sum(a["tier"]==16 for a in c0.values())
        peak_value=max((a["peak"] for a in c0.values() if a["tier"]==16),default=100.)
        pitch21=max((a["pitch"] for a in c0.values()),default=100.)
        ranks[id]=(len(q["pass16"]),covered,peak_value,pitch21)
    ids=list(source);added=[]
    if ids:
        lead=min(ids,key=lambda k:(-ranks[k][0],-ranks[k][1],ranks[k][2],ranks[k][3]))
        added.append(lead)
        compete=[x for x in ids if x!=lead and len(source[x]["formal"])==2]
        if compete:
            near=[x for x in compete if ranks[x][1]>0 and ranks[x][2]<=ranks[lead][2]+.30] or compete
            alt=min(near,key=lambda x:(-ranks[x][0],-geometric.get(x,{}).get("proxy",-10000.),
                  max((v["roll"] for v in source[x]["capacity"].values() if v["tier"]==16),default=50.),
                  ranks[x][2]))
            added.append(alt)
    dump("450代表点及选择理由.json",dict(ids=[REF_ID,BASE_ID,*added],reason=[
         "O4P3 archived stow contrast, O4P4 support baseline",
         "first prefer two-side tier16 passes, then coverage and lower peak at tier16",
         "second among comparable points prefer less horizontal plate/wheel overlap"],
              candidates=source,ranking=ranks,horizontal_geometry_by_point=geometric))
    return added


def run():
    add=find_reps()
    reg=read("回归及阶段关口.json")
    for q in reg["O4P3"]:emit("450四轮及双脚收纳见证.jsonl",dict(q["data"],source="baseline 450 independently rebuilt"))
    log=Ledger("compat","450定姿及收纳采样")
    cf=configs()
    with n.free_roll_model():
        for id in [BASE_ID,*add]:
            with log.at(id):
                records,scan=wheel_shapes(cf[id],log)
                for a in records:emit("450四轮及双脚收纳见证.jsonl",dict(a,source="independent 450 rebuild"))
                for a in scan:emit("450收纳全采样.jsonl",a)
                print(id,[(p["grade"],p.get("tested_deg"),p["status"]) for p in records],flush=True)
    print("wheel calls",log.count,flush=True)


if __name__=="__main__":run()

