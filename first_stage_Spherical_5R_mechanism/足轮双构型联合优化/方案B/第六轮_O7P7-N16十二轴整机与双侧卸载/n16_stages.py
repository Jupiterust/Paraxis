"""Path sampling, release gates, and independent closure of the signed program."""
import sys
import numpy as np
from scipy.optimize import minimize
import n16_run as r
import n16_model as m

def result(token):
    return m.read(r.OUT/"逐帧"/(token+".json"))

def normal(row,side):
    return row["metrics"]["force_world_by_contact_role"][1-int(side=="R")][0][2]

def field(row):
    return np.asarray(row["metrics"]["slot_contact_force"])

def node(ctx,pack,sd,i,d,sub="",use_ref=True):
    if i in d:
        return d[i]
    prior=max((k for k,v in d.items() if k<i and v["passed"]),default=0)
    ref=field(d[prior]) if use_ref else None
    n=r.old_normal(ctx,i) if i<64 else None
    v=r.do(ctx,pack,sd,i,normal=n,reference=ref,tag=sub)
    if not v["passed"] and v.get("status") not in (None,2):
        v=r.do(ctx,pack,sd,i,normal=n,reference=None,method="highs-ds",tag=sub+"_交叉")
    d[i]=v
    return v

def repair(ctx,pack,sd,i,diag,reference=None):
    """At h=0 or a lift frame, the single-support wrench is fixed by equilibrium."""
    floor,a0,_,_,_=r.problem(ctx,sd,i,space=False)
    _,_,anchor=r.key_state(ctx,sd,i)
    j=int(sd=="R")
    def margin(delta):
        p,why,_,_,_=r.problem(ctx,sd,i,r.shifted(anchor,delta),space=False)
        if p is None:return np.full(14,-8.)
        z=np.array([0.,0.,147.15])
        st=p["st"]
        v=p["mass"][1]["CG_m"]*[1.,1.,0.]
        X=p["xyz"]
        on=(p["legs"]==j)&(p["roles"]==0)
        # Linear force-coefficient fit; evaluate at the unique resultant application point.
        pick=np.flatnonzero(on)[[0,19,720-20,719]]
        co=np.linalg.lstsq(np.c_[np.ones(4),X[pick,:2]],p["matrix"][:,3*pick+2].T,rcond=None)[0]
        tau=-p["gravity1"]-147.15*np.r_[1.,v[:2]]@co
        loc=(v-st["stance"][j])@st["orientation"][j]
        cop=1000*min(loc[0]+.145,.025-loc[0],.045-abs(loc[1]))
        return np.r_[p["cap"]-abs(tau),cop,.05*(49.-max(abs(st["motor_deg"])))]
    def target(d):
        return -min(margin(d))+.002*np.dot(d,d)
    base=np.zeros(6)
    for k in (1,2):
        op,n=r.call(pack,sd,r.tkey(i)+f"_外层{k}","Powell",minimize,target,base,method="Powell",
                    bounds=[(-1.,1.)]*6,options={"maxiter":12,"maxfev":64,"xtol":1e-4})
        row=r.do(ctx,pack,sd,i,pose=r.shifted(anchor,op.x),reference=reference,tag=f"_修复{k}")
        if row["passed"]:
            return row
        base=op.x
    return diag

def seq_summary(data,side):
    entries=[]
    last=None
    for i,r0 in sorted(data.items()):
        if not r0["passed"]:
            entries.append(dict(index=i,passed=False,issue=r0["issue"],status=r0.get("status")))
            continue
        z=r0["metrics"]
        fn=normal(r0,side)
        entry=dict(index=i,passed=True,key=r0["token"],weak_N=fn,
                   leg_max_Nm=max(abs(np.asarray(z["torque"][:8]))),ankle_max_Nm=max(abs(np.asarray(z["torque"][8:]))),
                   minimum_CoP_mm=min(a["edge_mm"] for a in z["cop"] if a is not None),
                   friction=z["friction_facet"],peak_kPa=z["pressure_peak_kPa"],
                   angle_max_deg=max(abs(np.asarray(z["axes_deg"]))),
                   min_foot_gap_mm=min(z["foot_gaps_m"])*1000,
                   weak_board_gap_mm=z["foot_gaps_m"][1-int(side=="R")]*1000)
        if last is not None:
            ix,pr=last
            old=pr["metrics"]
            entry.update(from_index=ix,
                weak_load_delta_N=fn-normal(pr,side),
                force_jump_N_by_side=np.max(abs(field(r0)-field(pr)).reshape(2,720,3),axis=1),
                pose_delta=np.asarray(r0["pose"])-pr["pose"],
                torque_delta_Nm=np.asarray(z["torque"])-old["torque"])
        last=(i,r0)
        entries.append(entry)
    return entries

def save_path(pack,sd,d):
    m.save(f"{pack}_{sd}_覆盖与相邻格力.json",seq_summary(d,sd))

def run_B(ctx):
    e0=result("A_C_000")
    for sd in "LR":
        initial=result(f"A_{sd}_064")
        d={0:e0}
        if initial["passed"]:
            d[64]=initial
        for idx in (1,16,32,48,63,64):
            node(ctx,"B",sd,idx,d)
        if not d[64]["passed"]:
            d[64]=repair(ctx,"B",sd,64,d[64],field(d[63]) if d[63]["passed"] else None)
        for idx in range(4,64,4):
            node(ctx,"B",sd,idx,d)
        summary=seq_summary(d,sd)
        pairs=[]
        if d[64]["passed"]:
            i0=max((k for k,v in d.items() if k<64 and v["passed"]),default=0)
            prior=d[i0]
            end=r.do(ctx,"B",sd,64,pose=np.array(d[64]["pose"]),reference=field(prior),tag="_接续")
            if end["passed"]:d[64]=end
        for z in summary:
            if z["passed"] and z.get("from_index") is not None:
                severity=min(11.16-z["leg_max_Nm"],10.-z["ankle_max_Nm"],(z["minimum_CoP_mm"]-5)*.1)
                pairs.append((severity,z["from_index"],z["index"]))
        # Include early startup, terminal unloading, and four tight intervals.
        pairs=sorted(pairs)[:4]+[(0.,0,1),(0.,63,64)]
        for _,a,b in pairs:
            node(ctx,"B",sd,(a+b)/2,d,sub="_加密")
        save_path("B",sd,d)

def run_C(ctx):
    for sd in "LR":
        cover=m.read(r.OUT/f"B_{sd}_覆盖与相邻格力.json")
        end=next(z for z in cover if z["index"]==64)
        if not end["passed"]:
            m.save(f"C_{sd}_覆盖与相邻格力.json",[])
            continue
        d={64:result(end["key"])}
        for i in (66,68,72,76,80,65,67,70,74,78,79):
            q=node(ctx,"C",sd,i,d)
            if not q["passed"]:
                prev=max((k for k,z in d.items() if k<i and z["passed"]),default=64)
                d[i]=repair(ctx,"C",sd,i,q,field(d[prev]))
        save_path("C",sd,d)

def independent_grid(ctx, entry):
    p,why,_,_,_=r.problem(ctx,"L" if entry["side"]=="C" else entry["side"],entry["frame"],
                         np.asarray(entry["pose"]),entry["normal_target"],space=False)
    if why:return dict(issue=why)
    x=np.r_[field(entry)[p["cell"]].ravel(),0.]
    ans=m.evaluate(p,x)
    ax=ans["torque"]-np.array(entry["metrics"]["torque"])
    return dict(checks=ans["checks"],float6=ans["floating"],drive_diff=np.max(abs(ax)),verified=ans["pass_"])

def run_D(ctx,files):
    import n16_verify as iv
    e0=result("A_C_000")
    check=[dict(source=e0["token"],original_grid=independent_grid(ctx,e0))]
    # Independent dual-simplex route; objective tier is identical.
    z=r.do(ctx,"D","C",0,method="highs-ds",tag="_独立")
    check[-1]["separate_result"]=z["token"]
    check[-1]["forward_check"]=iv.redo_fk(ctx,e0,"C")
    check[-1]["mass_virtual_work"]=iv.virtual_mass(ctx,np.array(e0["pose"]),"L",0)
    for sd in "LR":
        b=m.read(r.OUT/f"B_{sd}_覆盖与相邻格力.json")
        c=m.read(r.OUT/f"C_{sd}_覆盖与相邻格力.json")
        found={w["index"]:w for w in b+c if w["passed"]}
        if not found:continue
        keys={k for k in (63,64,65,80) if k in found}
        for measure in ("leg_max_Nm","ankle_max_Nm","friction","peak_kPa"):
            keys.add(max(found,key=lambda k:found[k][measure]))
        keys.add(min(found,key=lambda k:found[k]["minimum_CoP_mm"]))
        keys.discard(0)
        n_fk=min(len(keys),(28-len(keys)-(4 if 64 in found else 0))//2)
        check_fk=set(sorted(keys,key=lambda j:(j not in (63,64,65,80),j))[:n_fk])
        for i in sorted(keys):
            prev=result(found[i]["key"])
            z=dict(source=prev["token"],original_grid=independent_grid(ctx,prev),
                   forward_check=iv.redo_fk(ctx,prev,sd) if i in check_fk else [],mass_virtual_work=iv.virtual_mass(ctx,np.array(prev["pose"]),sd,i))
            x=r.do(ctx,"D",sd,i,method="highs-ds",pose=np.asarray(prev["pose"]),
                   normal=prev["normal_target"],tag="_独立")
            z["separate_result"]=x["token"];z["separate_pass"]=x["passed"]
            check.append(z)
        if 64 in found:
            pose=np.asarray(result(found[64]["key"])["pose"])
            for name,value in (("杆增驱减",.020),("杆减驱增",-.020)):
                r.do(ctx,"D",sd,64,pose=pose,transfer=value,tag="_"+name)
            for cap in (8.,12.):
                r.do(ctx,"D",sd,64,pose=pose,cap=cap,tag=f"_{cap:g}Nm")
    m.save("D_独立格力与六维残差.json",check)
    iv.exact_archive(files,ctx)

if __name__=="__main__":
    files,ctx=r.inputs()
    cmd=sys.argv[1]
    assert m.read(r.OUT/"A_放行.json")["E0"]=="A_C_000"
    if cmd=="B":run_B(ctx)
    elif cmd=="C":run_C(ctx)
    elif cmd=="D":run_D(ctx,files)
    else:raise ValueError(cmd)
