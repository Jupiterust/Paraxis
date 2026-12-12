"""Independent readback of wrenches, mirror pairs, and fixed-pose contact bounds."""
from phase2_c import *

def independent(p,x):
    st=p["st"]
    z=n16.evaluate(p,x)
    W=wrench_vector(p,x)
    D=independent_wrench_map(p)
    T=-p["gravity1"]+D[0]@W[0]+D[1]@W[1]
    world={}
    worst_force=0.
    worst_moment=0.
    max_support=0.
    exact_ports=[]
    for i,physical in enumerate(p["feet"]):
        approx_E=st["E"][i]
        exact_E=physical["E"]
        physical["yaw_axis_world"]=st["axes"][i,2]
        f=n16.ankle_independent(physical,W[i][:3],W[i][3:]-np.cross(exact_E,W[i][:3]),i)
        exact_ports.append(f)
        R=np.array(f["R_comp_to_world"])
        E=np.array(f["E_world_m"])
        U,V=np.array(f["U"]),np.array(f["V"])
        Gp=[p0 for p0 in p["feet"][i]["new_parts"] if p0["host"]=="长杆"]
        weights=np.array([R.T@[0.,0.,-n16.G*v["m"]] for v in Gp])
        eqF=np.array(f["rod_force_on_rod_U"])+f["rod_force_on_rod_V"]+weights
        eqM=np.cross(V-U,f["rod_force_on_rod_V"])+np.cross((V-U)/2,weights)
        worst_force=max(worst_force,maxabs(eqF))
        worst_moment=max(worst_moment,maxabs(eqM))
        banks=[]
        for kk in ("O_on_support","F_on_CPE","E_on_CPE"):
            arr=np.asarray(f[kk]).reshape(-1,2,3)
            forces=arr[:,0,:]@R.T
            moments=arr[:,1,:]@R.T
            refs={"O_on_support":E+np.asarray(f["O_comp_m"])@R.T,"F_on_CPE":np.array([E+R@np.asarray(f["F_comp_m"])]),
                  "E_on_CPE":np.array([E])}[kk]
            banks.append(dict(interface=kk,refs=refs,force=forces,moment=moments,
                              world_origin_moment=moments+np.cross(refs,forces)))
        # At the complete assembly E and F, add only the retained direct-on-CPE parts.
        # Motion/force on the rods and O ports remains internal.
        out_force=banks[1]["force"][0]+banks[2]["force"][0]
        out_moment=banks[1]["world_origin_moment"][0]+banks[2]["world_origin_moment"][0]
        direct=set(("驱动1","驱动2","支承桥","夹具"))
        for r0 in p["feet"][i]["new_parts"]:
            if r0["host"]=="CPE" and r0["name"].split("_",1)[1] not in direct:
                F=np.array([0.,0.,-n16.G*r0["m"]])
                out_force+=F
                out_moment+=np.cross(r0["r"],F)
        massw=np.array([0.,0.,-n16.G*sum(r0["m"] for r0 in p["feet"][i]["new_parts"])])
        wm=sum(np.cross(r0["r"],[0.,0.,-n16.G*r0["m"]]) for r0 in p["feet"][i]["new_parts"])
        local_err=np.r_[out_force,out_moment]-np.r_[massw,wm]-W[i]
        world["LR"[i]]=dict(ports=banks,wrench_balance=local_err,rod_balance_N=eqF,rod_balance_Nm=eqM,
                           yaw_reaction_Nm=f["yaw_on_CPE_Nm"],ground_wrench=W[i],E_point_offset_m=exact_E-approx_E,
                           approximate_E_moment_shift_Nm=np.cross(exact_E-approx_E,W[i][:3]),near_far=[(u["near"],u["far"]) for u in f["support"]])
        max_support=max(max_support,maxabs(local_err))
    check=max(maxabs(T-z["torque"]),maxabs(np.r_[exact_ports[0]["tau"],exact_ports[1]["tau"]]-z["torque"][8:]))
    return dict(passed=bool(check<=1e-6 and max_support<=1e-6 and worst_force<=1e-5 and worst_moment<=1e-6
                           and maxabs(z["floating"][:3])<=1e-5 and maxabs(z["floating"][3:])<=1e-6),
                torque=T,axis_map_error_Nm=check,max_local_wrench_residual=max_support,world=world,
                floating=z["floating"],contact_wrenches_world_origin=W,
                drive_efforts_are_same_stageI_chart=True)

def rebuild(ctx,key,side):
    w=load_witness(key)
    p,issue,_=problem(ctx,side,w["frame"],w["x_world_m_rad"])
    if p is None:return dict(key=key,pass_=False,issue=issue)
    x=grid_vector(p,w["contact"]["grid"])
    ans=independent(p,x)
    force_axes=ans["torque"]
    margin=1.-abs(force_axes)/CAPS
    res=dict(key=key,pass_=ans["passed"] and w["pass_"],answer=ans,capacity_nominal=w["axis_capacity_pass"],
             lower_normalized_margin=np.min(margin)-conservative_band(p))
    return res

def mirror_check(ctx,fi,left,right):
    w=load_witness(left)
    v=load_witness(right)
    p,err,_=problem(ctx,"L",fi,w["x_world_m_rad"])
    q,err2,_=problem(ctx,"R",fi,v["x_world_m_rad"])
    if p is None or q is None:return dict(pass_=False,issue=[err,err2])
    mirror_pose=np.asarray(w["x_world_m_rad"])*[1,-1,-1,1,-1,1]
    rel=ranks(p["eq"])[0]
    dpose=nr.correction(np.asarray(v["x_world_m_rad"]),mirror_pose)
    if maxabs(dpose)>1e-7:return dict(pass_=None,issue="候选非严格镜像，保持两侧独立",offset=dpose)
    P,area=n16.hp.CELLDATA["HPT_slot32"]
    perm=np.array([np.argmin(np.linalg.norm(P-x@MIR,axis=1)) for x in P])
    assert len(set(perm))==720 and maxabs(P[perm]-P@MIR)<1e-12
    grid=np.asarray(w["contact"]["grid"]).reshape(2,720,3)
    old=independent(p,grid_vector(p,grid.reshape(1440,3)))
    vgrid=(grid[::-1,perm,:]@MIR).reshape(1440,3)
    bf=independent(q,grid_vector(q,vgrid))
    mp=[5,4,7,6,1,0,3,2,10,11,8,9]
    sign=np.r_[np.ones(8),-np.ones(4)]
    torque=maxabs(np.asarray(old["torque"])[mp]*sign-bf["torque"])
    res=[]
    for s,t in zip("LR","RL"):
        for a,b in zip(old["world"][s]["ports"],bf["world"][t]["ports"]):
            df=maxabs(a["force"]@MIR-b["force"])
            dm=maxabs(-a["moment"]@MIR-b["moment"])
            de=maxabs(a["refs"]@MIR-b["refs"])
            res.append(dict(interface=a["interface"],side=s,force_N=df,moment_Nm=dm,ref_m=de))
    return dict(pass_=bool(old["passed"] and bf["passed"] and torque<=1e-6 and all(
                   a["force_N"]<=1e-5 and a["moment_Nm"]<=1e-6 and a["ref_m"]<=1e-7 for a in res)),
                frame=fi,left=left,right=right,torque_difference_Nm=torque,interfaces=res,pose_difference=dpose)

def replay_forward(ctx,sd,key):
    w=load_witness(key)
    p,reason,source=problem(ctx,sd,w["frame"],w["x_world_m_rad"])
    ret=[]
    for f in p["feet"]:
        def solve(_):
            e=n16.df.forward_newton(f["g"],f["k"]["theta_rad"],f["q"]+np.array([.002,-.002]),limit=24)
            return OptimizeResult(x=e["q_rad"],status=0 if e["success"] else 1,nit=e["iterations"],
                                  message=str(e["residual_m"].tolist()))
        z,idx=consume("D",sd,"independent",w["frame"],key+"_"+f["g"]["side"]+"_正解","独立正解",
                      solve,initial=f["q"]+[.002,-.002],maxiter=24)
        qerr=maxabs(z.x-f["q"])
        back=n16.df.inverse(f["g"],z.x)
        berr=maxabs(n16.df.WRAP(back["theta_rad"]-f["k"]["theta_rad"])) if not back["stop"] else None
        ret.append(dict(side=f["g"]["side"],call=idx,passed=bool(z.status==0 and qerr<=1e-5 and berr is not None and berr<=1e-5),
                        q_error_rad=qerr,motor_error_rad=berr))
    return ret

def run_D(ctx, reuse=False):
    previous=j(OUT/"D_独立复核与控制项交付.json") if reuse else None
    items=[]; mirror=[]; design=[]; release=[]
    for side in "LR":
        C=j(OUT/f"C_{side}_局部候选和接续.json")
        keys=[f"A_{side}_{k:03}" for k in (64,65,80)]
        keys+=[v["selected"]["witness"] for v in C["events"].values() if v["selected"]]
        keys+=[v["witness"] for v in C["link"]["rows"] if v["passed"]]
        for fi in (63,64,65,80):
            b=j(OUT/f"B_{side}_{fi:03}_联合域与接触.json")
            keys.append(b["pressure_minimum"]["witness"])
            if fi==63:
                keys.append(b["m_optimized"]["witness"])
                keys.extend(z[d]["witness"] for z in b["directions"] for d in ("pre","post") if "witness" in z[d])
        bwi={}
        for key in dict.fromkeys(keys):
            a=rebuild(ctx,key,side)
            items.append(a); bwi[key]=a
        for fi in (64,65,80):
            if reuse:
                items.append(next(q for q in previous["independent"] if q.get("side")==side and q.get("frame")==fi and "verification_of_B_interval" in q))
                continue
            p,_,source=problem(ctx,side,fi)
            P=lp_data(p,"pressure")
            res,num=call_lp(P,("D",side,"independent",fi,f"D_{side}_{fi:03}_压力独立"),method="highs-ds",
                           initial="独立 dual simplex，保持同一固定姿态与零切向数学化简")
            B=j(OUT/f"B_{side}_{fi:03}_联合域与接触.json")["pressure_minimum"]
            data=dict(side=side,frame=fi,source=B["witness"],status=int(res.status),call=num,
                      verified=bool(bwi[B["witness"]]["pass_"]),verification_of_B_interval=None)
            if res.success and raw_feasible(P,res.x):
                xx=res.x.copy();xx[-1]=0.
                kw=f"D_{side}_{fi:03}_压力独立"
                qq=witness(p,xx,kw,"D")
                dl=80.*dual_bound(P,res)["value"]
                bounds=[dl,qq["contact"]["max_pressure"]]
                test=B["interval_kPa"]
                data.update(verification_of_B_interval=bool(qq["pass_"] and bounds[0]<=test[1]+1e-7 and test[0]<=bounds[1]+1e-7),
                            witness=kw,interval_kPa=bounds,dual=dual_bound(P,res))
            else:
                # Independently verify the original dual and display the alternative solver stop.
                y=np.asarray(B["dual"]["dual_inequality"])
                z=np.asarray(B["dual"]["dual_equality"])
                rb=P["c"]-P["eq"].T@z-P["ub"].T@y
                lo,hi=np.array(P["bounds"]).T
                value=80.*(P["b"]@z+P["u"]@y+np.minimum(rb*lo,rb*hi).sum()-B["dual"]["roundoff_allowance"])
                data.update(verification_of_B_interval=bool(maxabs(np.maximum(y,0.))<=1e-12 and
                       abs(value-B["interval_kPa"][0])<=1.01e-7),recomputed_lower_kPa=value)
            items.append(data)
        alt=[]
        for fi,value in product((64,65,80),(8.,12.)):
            p,_,src=problem(ctx,side,fi)
            T=np.asarray(src["metrics"]["torque"])
            peak=maxabs(T[8:])
            alt.append(dict(side=side,frame=fi,cap_Nm=value,torque=T,compatible=peak<=value,peak=peak,margin_Nm=value-peak,
                            evidence="固定单支撑扳手唯一。解的容量回放和解析外界，不附新增配载。"))
        save(f"D_{side}_容量对照.json",dict(capacity=alt,old_mass_perturbation=[
             dict(source=str(STAGE/"逐帧"/f"D_{side}_064_{tag}.json"),tone=j(STAGE/"逐帧"/f"D_{side}_064_{tag}.json")["metrics"]["torque"])
              for tag in ("杆增驱减","杆减驱增")]))
        for k in (64,80):
            c=C["events"][str(k)]["selected"]
            if not c:continue
            kk=c["witness"];v=load_witness(kk)
            fp=next(i["forward"] for i in previous["reusable"] if i["candidate"]==kk) if reuse else replay_forward(ctx,side,kk)
            retested=bwi[kk]["pass_"] and all(x["passed"] for x in fp)
            # Re-read the exact endpoint from the independently rebuilt connection.
            ep=next(q for q in C["link"]["rows"] if q["frame"]==k)
            compatible=C["link"]["passed"] and all(bwi[q["witness"]]["pass_"] for q in C["link"]["rows"] if q["passed"])
            release.append(dict(side=side,frame=k,candidate=kk,checked=retested,finite_link=compatible,
                                endpoint_key=ep["key"],kind="有限接续见证" if compatible else "孤立端点见证",
                                forward=fp,improvement_lower=c["improvement_lower"]))
            if retested:
                for s0,f in bwi[kk]["answer"]["world"].items():
                    for port in f["ports"]:
                        for i,(F,M,Rf) in enumerate(zip(port["force"],port["moment"],port["refs"])):
                            design.append(dict(side=side,frame=k,key=kk,physical_foot=s0,interface=port["interface"],channel=i+1,
                                               force_world_N=F,moment_world_Nm=M,reference_world_m=Rf,
                                               joint_torque=v["result"]["torque"],joint_deg=v["result"]["axes_deg"]+v["result"]["N16_deg"],
                                               yaw_Nm=f["yaw_reaction_Nm"],station_reactions=f["near_far"]))
    for fi in (64,65,80):
        mirror.append(mirror_check(ctx,fi,f"A_L_{fi:03}",f"A_R_{fi:03}"))
    for fi in (64,65,80):
        ll,rr=[j(OUT/f"C_{s}_局部候选和接续.json") for s in "LR"]
        def match(z):return next((f for f in z["link"]["rows"] if f["frame"]==fi and f["passed"]),None)
        a,b=match(ll),match(rr)
        if a and b:mirror.append(mirror_check(ctx,fi,a["witness"],b["witness"]))
    save("D_独立复核与控制项交付.json",dict(independent=items,mirror=mirror,design=design,reusable=release))
    return dict(independent=items,mirror=mirror,design=design,reusable=release)
