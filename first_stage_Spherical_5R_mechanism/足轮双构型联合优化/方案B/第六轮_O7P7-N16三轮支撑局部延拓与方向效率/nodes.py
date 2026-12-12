"""Construct one approved node at a time and retain the full same-pose evidence."""
from execute import *

def signed_limits(q,t,v,k,ep,inp,legacy):
    pairs=[]
    for j in range(2):
        L=legacy.terms(j,t,inp,k,ep,"iv")
        pp=L["points"]["E"]
        guard=iv.mpf([-2e-12,2e-12])
        footref=iv.mpf(float(q["actual"]["foot_m"][j][1]))
        # 8 mm A board is rigid and horizontal. The maximum vertex lever
        # propagates residual orientation into the material-height bound.
        arm=max(np.linalg.norm(x) for x in q["profile"]["LR"[j]])+2e-12
        dh=guard*(1+arm)
        w=L["points"]
        pairs.append(dict(X=scalar_box(pp[0]+dh),Y=scalar_box(footref+dh),Z=scalar_box(pp[1]+dh),
            floor=scalar_box(pp[1]-.05+dh),WM=scalar_box(w["W"][1]-iv.mpf(float(ep[j]["rmain"]))+dh),
            WA=scalar_box(w["A"][1]-iv.mpf(float(ep[j]["raux"]))+dh),C_disc=scalar_box(L["cdisc"]),D_disc=scalar_box(L["ddisc"])))
    def difference(a,b):
        return [np.nextafter(a[0]-b[1],-np.inf),np.nextafter(a[1]-b[0],np.inf)]
    fx=[tuple(p["X"]) for p in pairs]
    # Same fixed X references. Their stored decimal values are padded explicitly.
    xr=arr(v["Q_sole_ref"])[:,0]
    rel0=difference(fx[1],fx[0])
    rr=float(xr[1]-xr[0])
    bd=[(rel0[0]-rr-4e-12)*1000,(rel0[1]-rr+4e-12)*1000]
    absd=[min(abs(x) for x in bd),max(abs(x) for x in bd)] if bd[0]*bd[1]>0 else [0.,max(abs(x) for x in bd)]
    return dict(foot=pairs,g_mm=1000*arr(pairs[0]["floor"]),d_mm=absd)

def diff(a,b):
    return [np.nextafter(a[0]-b[1]-1e-10,-np.inf),np.nextafter(a[1]-b[0]+1e-10,np.inf)]
def quotient(a,b):
    assert min(b)>0
    r=[x/y for x in a for y in b]
    return [np.nextafter(min(r),-np.inf),np.nextafter(max(r),np.inf)]

def base_node(q,u,k,card,ep,z,st,crank,wheels,legacy):
    inp=dict(body_start=arr(card["Q_body"]),v0=np.zeros(3))
    b=signed_limits(q,0,card,k,ep,inp,legacy)
    for key,x in (("g_mm",card["Q_g_mm"]),("d_mm",card["Q_d_mm"])):
        assert b[key][0]<=x<=b[key][1]
    p=arr(card["Q_body"])
    return dict(key=q["key"],body=p,refs=card["Q_sole_ref"],foot=st["stance"],
      g=card["Q_g_mm"],d=card["Q_d_mm"],bounds=b,phase={d["key"]:d["to_rad"] for d in q["phase"]}|{"WA-L":None},
      wheels=wheels,legs=st["motor_deg"],cranks=np.r_[tuple(x["angle_deg"] for x in crank)].ravel(),
      host=np.zeros(2),rotation=p[2:5],
      cpe=[transform_points(k,{"C":p0[0],"E":p0[3]}) for p0 in st["st"]["xyz"]],
      t=0.,pass_=True)

def b_geometry(key,tag,t,card,ep,q,Q,prev,k,legacy,z,edge,ctx):
    if tag=="End":
        stamp=get(OUT/f"{key}_Half_关口.json")
        assert stamp["passed_all"] and stamp["route"]==key and stamp["node"]=="Half"
    nd=f"{key}_{tag}"
    append("节点顺序.jsonl",dict(event="generate_one_fixed_pose",route=key,node=tag,parent=prev["key"],key=nd,t=t))
    raw=arr(card["directions"][key]["v"])
    inp=dict(body_start=arr(card["Q_body"]),**vector(raw))
    p=inp["body_start"].copy()
    p[[0,1,5]]+=t*inp["v0"]
    tt=[legacy.terms(i,t,inp,k,ep) for i in range(2)]
    sites=[legacy.compose(i,point,ep) for i,point in enumerate(tt)]
    fr=[transform_points(k,pt) for pt in sites]
    pitch=arr([math.atan2(-c[2,0],c[0,0]) for c in fr])
    zmod=z.m;des=ctx[1][0]
    st=legacy.assembled(sites,pitch,k,p,des,zmod)
    act=z.body_pose(st)
    foot=st["stance"]; rf=arr(card["Q_sole_ref"]); e=foot-rf
    body_delta=act[[0,1,5]]-arr(card["Q_pose_reference"])[[0,1,5]]
    body_angle=(mat(act)*mat(arr(card["Q_pose_reference"])).inv()).as_rotvec()
    wheels=z.all_wheels(st,des)
    st["wheel_gaps"]=arr([w["contact_gap_m"] for w in wheels]).reshape((2,2))
    cranks=zmod.foot_geometry(st,ctx[-1],True)
    issues=[]
    if any(x["k"]["stop"] is not None for x in cranks):
        return dict(key=nd,pass_=False,reason="N16同支不可用",stops=[x["k"]["stop"] for x in cranks]),None,None
    checks=[]
    fa=list(st["pressure_lowest_m"])
    for i in range(2):
        co=np.array([r for r in q["profile"]["LR"[i]]])+foot[i]
        assert mx(co[:,2]-fa[i])<1e-12
    bound=signed_limits(q,t,card,k,ep,inp,legacy)
    for j,v in enumerate(bound["foot"]):
        assert v["floor"][0]>0 and max(abs(x) for x in v["WM"])<1e-7
        assert (v["WA"][0]>0 if j==0 else max(abs(x) for x in v["WA"])<1e-7)
        for kk,lab in enumerate("XYZ"):
            assert max(abs(s-rf[j,kk]) for s in v[lab])+2e-12<.02
    mm=dict(body_mm=body_delta*1000,body_rotation_deg=np.rad2deg(body_angle),foot_XYZ_mm=e*1000)
    abswin=dict(body_both_sign_mm=20.-np.stack((mm["body_mm"],-mm["body_mm"])),
                body_both_sign_deg=3.-np.stack((mm["body_rotation_deg"],-mm["body_rotation_deg"])),
                foot_both_sign_xyz_mm=20.-np.stack((mm["foot_XYZ_mm"],-mm["foot_XYZ_mm"])),
                body_min_margins_mm=20.-abs(mm["body_mm"]),sole_min_margins_mm=20.-abs(mm["foot_XYZ_mm"]))
    for name,x in abswin.items():
        if min(arr(x).ravel())<=PERR:issues.append(name)
    body_cmd_error=mx(act-p)
    body_rotation_error=(mat(act)*mat(Q["body"]).inv()).magnitude()
    cmd=np.array([.04*t,0.])
    actual_turn=np.array([Rotation.from_matrix(R@c.T).as_rotvec() for R,c in zip(fr,Q["cpe"])])
    CPE_error=max((Rotation.from_rotvec(x)*Rotation.from_rotvec(-y*UNIT)).magnitude() for x,y in zip(actual_turn,cmd))
    checks.append(dict(body_pos_error_m=body_cmd_error,body_rot_error_rad=body_rotation_error,
                      commanded_CPE_turn_rad=cmd,readback_CPE_rotvec=actual_turn,CPE_command_error_rad=CPE_error))
    if body_cmd_error>1e-7 or max(CPE_error,body_rotation_error)>1e-8:issues.append("独立命令漂移")
    legs=st["motor_deg"];curves=np.r_[tuple(a["angle_deg"] for a in cranks)].ravel()
    q_sine,upper,_=zmod.hp.u.s.phase_margin(st)
    base_constraints=dict(leg_angle=49.-abs(legs),theta=10.-abs(st["theta_deg"]-90),
                          ankle=arr([30,110,.05])-abs(np.rad2deg(st["angles"])),lower_sine=q_sine-.012,
                          upper_singular=upper-.001,link_clearance_from_floor=st["st"]["xyz"][:,:3,2].min()-.00695)
    if any(np.min(x)<0 for x in base_constraints.values()):issues.append("原关节／腿杆几何门限")
    phase={"WA-L":None};turn=[];deriv=card["directions"][key]
    for j in KEEP:
        wheel=wheels[j];start=Q["wheels"][j];last=prev["wheels"][j]
        j0=j//2;ac=wheel["axis"];rad=wheel["radius"]
        host=(cmd[j0]-prev["host"][j0])*UNIT
        dx=wheel["center"]-arr(last["center"])
        angle=dx@np.cross(ac,UP)/rad-host@ac
        phase[wheel["wheel"]]=prev["phase"][wheel["wheel"]]+angle
        dxall=wheel["center"]-arr(start["center"])
        oracle=dxall@np.cross(ac,UP)/rad-(cmd[j0]*UNIT)@ac
        residual=[]
        for a,b in zip(last["contact_xyz_m"],wheel["contact_xyz_m"]):
            arm=arr(a)-last["center"]
            v=dx+np.cross(host+angle*ac,arm)
            epoint=np.array([UP,wheel["longitudinal"],wheel["lateral"]])@v
            residual.append(dict(point_before_m=a,point_after_m=b,material_normal_roll_lateral_m=epoint))
            assert mx(arr(b)-a-dx)<1e-12
        closure=phase[wheel["wheel"]]-Q["phase"][wheel["wheel"]]-oracle
        alpha=max(mx(x["material_normal_roll_lateral_m"]) for x in residual)
        if max(alpha,abs(closure)*rad)>1e-6:issues.append(wheel["wheel"]+" 无滑/相位")
        turn.append(dict(wheel=wheel["wheel"],hub_motion_m=dx,host_motion_rad=host,increment_rad=angle,
                         phase_from_Q_rad=oracle,archive_q_phase_rad=Q["phase"][wheel["wheel"]],
                         telescoped_phase_error_rad=closure,material_error_max_m=alpha,
                         material_error_upper_m=alpha+2e-10,per_band=residual))
    # Consecutive and cumulative errors are propagated independently. These
    # baselines all use the same C1 reference stored in A.
    d=1000*abs(e[1,0]-e[0,0]);g=1000*fa[0]
    def change(source):
        dg=diff(source["bounds"]["g_mm"],bound["g_mm"])
        dd=diff(source["bounds"]["d_mm"],bound["d_mm"])
        dx=(act[0]-source["body"][0])*1000.
        sig=source["foot"]-rf
        x=abs(sig*1000)-abs(e*1000)
        return dict(parent=source["key"],G_mm=source["g"]-g,D_mm=source["d"]-d,G_bound_mm=dg,D_bound_mm=dd,
                    body_X_cost_mm=dx,foot_relative_XYZ_motion_mm=(foot-source["foot"])*1000,foot_margin_change_mm=x,
                    X_per_g=dx/(source["g"]-g) if dg[0]>0 else None,
                    X_per_g_bound=quotient([dx-1e-8,dx+1e-8],dg) if dg[0]>0 else None,
                    d_per_g=(source["d"]-d)/(source["g"]-g) if dg[0]>0 else None,
                    d_per_g_bound=quotient(dd,dg) if dg[0]>0 else None)
    cumulative=change(Q);step=change(prev)
    if min(cumulative["G_bound_mm"][0],cumulative["D_bound_mm"][0],step["G_bound_mm"][0],step["D_bound_mm"][0])<=0:
        issues.append("实际改善下界")
    rod_err=[];space=[];root=[]
    for i,(f,p0) in enumerate(zip(cranks,sites)):
        O,C,D,P,E=(p0[x] for x in ("O","C","D","P","E"))
        root.append(dict(side="LR"[i],C_negative_root_m=tt[i]["relative_C"][0],D_branch=ep[i]["D_signed"],
                         C_disc_m2=tt[i]["cdisc"],D_disc_m2=tt[i]["ddisc"],
                         N16_branch=f["k"]["assembly_sign"],N16_disc_m4=f["k"]["inverse_discriminant_m4"]))
        rod_err.extend([np.linalg.norm(a-b)-k[n] for n,a,b in (("OC",O,C),("OD",O,D),("CP",C,P),("DP",D,P),("CE",C,E))])
        s0=f["space"];r=f["resolution"]
        space.append(dict(side="LR"[i],data=s0,resolution=r,scope="轴线、加粗杆段、夹具、轮、横桥均用归档代理；横桥/CPE未分离"))
        if s0["hits"] or s0["min_side_mm"]<=0 or r["rod_m"]>1e-6 or min(r["min_B"],r["min_A"])<=1e-11 or r["power_W"]>1e-8:
            issues.append("N16 几何代理／退化")
    if mx(rod_err)>5e-5 or mx(st["orientation"][:,2]-UP)>=1e-8:issues.append("腿闭环或足法向")
    # Continuous planar shared root, wheel center normals and phase relation.
    # Positivity of discriminants checked with scalar derivative envelopes
    # and arc Lipschitz, without generating an interior state.
    throughout=[]
    for j in range(2):
        z0=legacy.terms(j,0.,inp,k,ep)
        beta=.04 if j==0 else 0.
        ce_rate=beta*k["CE"]
        cz_abs=abs(z0["relative_C"][1])+t*(abs(inp["v0"][2])+k["w"]*ce_rate)+1e-10
        cx_low=math.sqrt(k["OC"]**2-cz_abs**2)
        P_rate=math.hypot(1,cz_abs/cx_low)*(abs(inp["v0"][2])+k["w"]*ce_rate)+k["CP"]/k["CE"]*ce_rate
        L0=z0["P_norm"];min_gap=min(L0-t*P_rate-(k["DP"]-k["OD"]),k["DP"]+k["OD"]-(L0+t*P_rate))
        f=cranks[j];gmod=f["g"]
        pitch0=f["q"].copy();pitch0[0]-=beta*t
        e0=zmod.df.points(pitch0,gmod,"LR"[j])[0]
        dp=e0-gmod["o"];L=gmod["L"];rho=gmod["rho_m"]
        CC=np.einsum("ij,ij->i",dp,gmod["e"]);SS=np.einsum("ij,ij->i",dp,gmod["v"])
        KK=(np.einsum("ij,ij->i",dp,dp)+rho**2-L**2)/2
        sweep=np.linalg.norm(e0,axis=1)*beta*t+1e-12
        de=sweep*rho;dk=np.linalg.norm(dp,axis=1)*sweep+.5*sweep**2
        min_disc=CC**2+SS**2-KK**2-(2*(abs(CC)+abs(SS))*de+2*de**2+2*abs(KK)*dk+dk**2)
        assert min_gap>0 and min(min_disc)>0
        throughout.append(dict(side="LR"[j],min_C_negative_X_abs_m=cx_low,OD_DP_circle_interior_m=min_gap,
                               N16_disc_lower_m4=min_disc,
                               guarded_WA_L_gap_m=(Q["wheels"][1]["contact_gap_m"]-beta*t*np.linalg.norm(arr(Q["wheels"][0]["center"])-Q["wheels"][1]["center"])-1e-10) if j==0 else None))
    assert throughout[0]["guarded_WA_L_gap_m"]>0
    secants=dict(body_delta_world_m=(act-Q["body"])[[0,1,5]],leg_deg=legs-Q["legs"],N16_deg=curves-Q["cranks"],
                  feet_m=foot-Q["foot"],delta_from_Q_tangent_leg_N16_deg=np.r_[legs-Q["legs"],curves-Q["cranks"]]-t*arr(deriv["shaft_deg"]),
                  delta_from_Q_tangent_feet_mm=(foot-Q["foot"])*1000-t*arr(deriv["foot_mm"]),
                  explanation="独立命令来自同一 Q 仿射精确参数，原符号两圆闭式和 N16 判别式保正，曲柄按同一主值展开。割线差来自该同支闭式变化。")
    result=dict(key=nd,route=key,node=tag,t=t,parent=prev["key"],body=act,ref_offsets=mm,
                foot=foot,cpe=fr,host=cmd,rotation=act[2:5],wheels=wheels,phase=phase,roll=turn,
                g=g,d=d,mean_mm=1000*np.mean(e[:,0]),legs=legs,cranks=curves,root=root,foot_gaps_mm=1000*arr(fa),
                leg_residual_m=rod_err,geometry_constraints=base_constraints,space=space,window=abswin,bounds=bound,
                independent=checks,secant=secants,from_Q=cumulative,from_previous=step,
                planar_continuation=throughout,pass_=not issues,issues=issues,position_reconstructed=sites)
    out(f"{nd}_B几何.json",result)
    append("节点顺序.jsonl",dict(event="B_gate",route=key,node=tag,key=nd,pass_=result["pass_"]))
    return result,st,cranks

