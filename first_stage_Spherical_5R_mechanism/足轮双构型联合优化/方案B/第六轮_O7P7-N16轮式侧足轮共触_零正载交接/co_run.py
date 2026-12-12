"""A-gated four- and three-wheel finite branches. Use archived inputs unchanged."""
from co_load import *
from co_a import matrix

STATIONS=(0.,17/1024,1/16,1/8,1/4)
def aware_geom(ctx,st,record):
    def validate(rec,targets):
        out=list(rec.get("issues",[]))
        if st is None:return out+[rec.get("issue","closure")]
        ct=edge.controls(ctx,st,True)
        rec["full_geometry"]=ct
        check=max(abs(rec["wheels"][i]["contact_gap_m"]) for i in targets)
        if check>EPS:out.append("地面约束")
        out.extend(a for a in ct["issues"] if a not in out)
        return out
    return validate

def mode4(ctx,tr,states,anchors,A):
    results=[]
    # First two poses are the exact archived keys. The next three preserve the
    # same horizontal axes, then a second bounded tilt trial at each raw anchor.
    for seed in (0,1):
        family=[]
        for idx,s in enumerate(STATIONS):
            if idx<2:
                ar=anchors[idx]
                if seed==1:
                    family.append(dict(s=s,source=ar["key"],cache_hit=True))
                    continue
                rec=dict(s=s,source=ar["key"],cached=True,feet=ar["foot_gap_m"],wheels=ar["wheel"],
                         wheel_force=ar["force"],phase_rad=ar["phase_rad"],scope="原完整初值；同一C1平面族左足净空不变")
                family.append(rec);continue
            ref,_,_,_,_=edge.parameters(tr,"C1",s)
            # Alternate left rim tilt is a separate pose diagnostic, no roller
            # continuity is inferred from it. 3° selected to keep axle effects
            # separate from the signed ±3° body window.
            L=(0.,0.,None) if seed==0 else (np.deg2rad(3.),0.,None)
            # Rerun the closed formula with low body height when present. One
            # evaluated tuple per coarse point and seed; no added retries.
            mods=np.array([0.,0.,-.020/.003,0.,0.,0.])
            st,n=spatial(ctx,tr,s,mods,L,detail=False)
            if st is not None:
                n["issues"]=aware_geom(ctx,st,n)(n,(0,1,2,3))
                if not n["issues"]:
                    n["support"]=loadtest(ctx,st,"4","B4",f"B4_{seed}_{idx}")
            family.append(n)
        results.append(dict(seed=anchors[seed]["key"],nodes=family))
    # Frozen fixed wheel axis and lateral no-slip at the two separated wheel
    # patches -> no yaw-rate of CPE. Both band normal rows enforce horizontal
    # axes in this full-width branch. The normal difference then fixes CPE
    # pitch and vertical translation. The horizontal/locked yaw sole has fixed Z.
    planar=dict(identity="固定全带同接地、原平面支号时：同腿两轮圆周最低点同时 z=0；两轮中心相对高度固定，CPE 绕轴倾角在原根上固定；足板水平且Yaw锁定，足轮高度差恒定。",
                gap_m=anchors[0]["foot_gap_m"][0],scope="当前原平面全带接触族；胎面换边仅记录同点与有限探针",
                wheel="WA-L",alternative_wheel_necessary=A[0]["release"][1]["subset"])
    save("B4_四轮分支与共触边界.json",dict(families=results,four_limit=planar,
          open_3=all(a["release"][1]["left_descend"] and a["release"][1]["subset"]["necessary"] and
                    sum(x["left_descend"] and x["subset"]["necessary"] for x in a["release"])==1 for a in A),
          no_full_contact_yet=True))
    return results

def candidate(ctx,tr,s,bend,base_dz=None):
    """Closed form movable body X and exact sole position. Compare one bounded pose per seed."""
    h0=.45
    xref,fr,_,_,_=edge.parameters(tr,"C1",s)
    if base_dz is None:base_dz=-min(.01990,max(0.,xref[5]-h0))
    # An analytic use of the same nominal station. X shifts both feet without
    # changing shape, so balancing the two offsets minimizes their max.
    x0,seed=flat_planar(ctx,tr,s,bend,(0.,base_dz,0.))
    if x0 is None:return None,seed
    dx=float(np.clip(-np.mean(seed["sole_offset_mm"][:,0])*.001,-.020,.020))
    st,q=flat_planar(ctx,tr,s,bend,(dx,base_dz,0.))
    if st is None:return st,q
    q["wheels"]=q["wheel"]
    q["g_foot"]=q["feet_gap_m"]
    q["pose"]=q["body"]
    return st,q

def anchor_at(ctx,tr,s,bend,body):
    st,g=flat_planar(ctx,tr,s,bend,body)
    if st is not None:
        g["wheels"]=g["wheel"];g["g_foot"]=g["feet_gap_m"];g["pose"]=g["body"]
    return st,g

def segment(ctx,first,second):
    a,A=first;b,B=second
    al=z.all_wheels(a,ctx[1][0]);bl=z.all_wheels(b,ctx[1][0])
    qa=M.hp.jm.rigid(a);qb=M.hp.jm.rigid(b)
    rec=[]
    for i,(w,v) in enumerate(zip(al,bl)):
        if i==1:
            rec.append(dict(wheel=RNAMES[i],free_in_air=True,orientation_phase_schedule="relative rotor phase free after release; hold actual rotor velocity model unspecified"))
            continue
        side=w["side"]
        H=np.array(qb[side]["CPE"]["R_world_from_local"])@np.array(qa[side]["CPE"]["R_world_from_local"]).T
        rot=Rotation.from_matrix(H).as_rotvec()
        arm=np.array(w["contact_xyz_m"][0])-w["center"]
        dx=v["center"]-w["center"]
        axle=w["axis"]
        dphi=np.dot(dx,np.cross(axle,UP))/w["radius"]-np.dot(rot,axle)
        slip=dx+np.cross(rot+dphi*axle,arm)
        rec.append(dict(wheel=w["wheel"],rotor_rad=dphi,rolling_arc_m=dphi*w["radius"],
                    hub_dx_m=dx,host_rotation_rad=rot,slip_m=[slip@w["longitudinal"],slip@w["lateral"],slip[2]],
                    points_error_m=max(abs(w["contact_gap_m"]),abs(v["contact_gap_m"])),
                    note="水平同轴平面族：每个承载轮沿 X；材料点轮相位由位移和宿主转角的精确线性积分决定。"))
    return rec

def mode3(ctx,tr,states,anchors):
    gate=j(OUT/"B4_四轮分支与共触边界.json")
    assert gate["open_3"]
    bend,expr=release_angle(ctx,tr)
    audit=[]
    for i,st in enumerate(states):
        stem=f"B3_锚{i}_WA-L零载"
        prior=OUT/"同帧"/(stem+".json")
        z0=loadtest(ctx,st,"3","B3",stem,reuse=j(prior) if prior.is_file() else None)
        audit.append(dict(anchor=anchors[i]["key"],s=anchors[i]["s"],g_m=anchors[i]["wheel"][1]["contact_gap_m"],
            preceding_positive_N=anchors[i]["force"][1]["resultant_N"][2],zero_load=z0,
            affine="同一刚体位形、全格零、轮力/扳手凸组合；WA-L 从历史正载到零，三保留轮两端均有正下界",
            original_phase=anchors[i]["phase_rad"]))
    assert all(k["zero_load"]["pass_"] for k in audit),audit
    # Both angular families are traced to one of the two locked initial keys.
    # Quadrature of the analytic branch is explicit and does not call a root solver.
    C=[]
    accepted=[]
    failures=[]
    for family in (0,1):
        rows=[]
        for id,s in enumerate(STATIONS):
            if family==0 and id==0 or family==1 and id==1:
                idx=family
                rows.append(dict(s=s,source=anchors[idx]["key"],g_foot=anchors[idx]["foot_gap_m"],wheel=anchors[idx]["wheel"],
                                 release=audit[idx],key=f"零载锚{idx}"))
                continue
            if family==1 and id==0:
                rows.append(dict(s=s,skip="原证据起于17/1024；此前归档轮式片段不重复"))
                continue
            alpha=bend if family==0 else .48*bend
            st,g=candidate(ctx,tr,s,alpha)
            g["seed"]=anchors[family]["key"]
            if st is None:
                rows.append(g);continue
            g["issues"]=aware_geom(ctx,st,g)(g,(0,2,3))
            if min(g["g_foot"])<-EPS:g["issues"].append("足板贯地")
            if g["wheels"][1]["contact_gap_m"]<=EPS:g["issues"].append("释放左辅轮未形成正间隙")
            if not g["issues"]:
                isol=loadtest(ctx,st,"3","B3",f"B3_{family}_{id}_垂向独立承载")
                g["static"]=isol
                if isol["pass_"]:accepted.append(g)
            else:
                g["support_necessary_only"]=analytic_support(ctx,st,"3")
                failures.append(g)
            rows.append(g)
        C.append(dict(seed=anchors[family]["key"],nodes=rows))
    save("B3_三轮初筛与卸载锚点.json",dict(release_only="WA-L",release=audit,roots=expr,
        coarse=C,accepted=accepted,failed_shaped=failures,planar_model="水平轴与平足；校正后两脚误差相对原C1锚。"))
    return C

def base_run():
    ctx,tr,st,anc=frozen()
    A=j(OUT/"A_速度矩阵与卸轮条件.json")
    mode4(ctx,tr,st,anc,A)
    mode3(ctx,tr,st,anc)

if __name__=="__main__":base_run()
