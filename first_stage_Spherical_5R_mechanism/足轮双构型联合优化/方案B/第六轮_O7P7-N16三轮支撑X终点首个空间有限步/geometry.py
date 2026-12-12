"""Four strict improvements and endpoint gate for the one signed target."""
from model import *

def start_readback(X,A,plan,k,a0,d0,C,proof,dphase):
    v=np.zeros(24)
    v[:3]=ar(plan["fixed_full_input"][:2])[[0,1]].tolist()[0]*np.array([.001,0,0])+np.array([0,0,.001])
    v[5]=plan["fixed_full_input"][5]
    assert abs(proof["chi_at_0_derivative_rad"])<1e-20
    start_ankle_rates=[]
    for i,side in enumerate("LR"):
        O=ar(a0[i]["O"])
        V0=ar(d0[i]["O"])
        yy=bodyrot(X["body"]).as_matrix()[:,1]
        for j,P in enumerate(("C","D")):
            rr=ar(a0[i][P])-O; d=ar(d0[i][P])-V0-np.cross(v[3:6],rr)
            col=-np.cross(yy,rr);ll=k[("OC","OD")[j]]
            v[6+4*i+2*j]=col@d/(ll*ll);v[7+4*i+2*j]=-yy@d/ll
        beta=plan["fixed_full_input"][2] if i==0 else 0.
        v[15+3*i]=beta
        for n,q in enumerate(("W","A")):
            wheel=2*i+n
            if wheel in KEEP:
                raw=X["wheels"][wheel]
                ax=ar(raw["axis"])
                v[20+wheel]=(np.cross(ax,UP)@d0[i][q])/raw["radius"]-ax@np.array([0.,beta,0.])
        asm=A["model"][i]
        start_ankle_rates.extend(ar(asm["N16_rates_rad"])@v)
    compare=ar(plan["start_tangent"])
    j=next(q for q in A["named_branches"] if q["id"]=="K012")
    diff=mx((v-compare)/np.r_[[.1]*3,[1.]*21])
    err=mx((ar(j["equivalent_J"])@v)/j["row_scale"])
    assert max(diff,err)<1e-8
    return dict(physical_24=v,diff_scaled=diff,eq_scaled=err,start_sole_point_rates_m=[q["E"] for q in d0],
                start_12_ankle_rates_rad=start_ankle_rates)

def assess(r,plan,X,A,B,k,ap,old,g0):
    C,roots,proof,a0,d0,rotor=g0
    z,edge,ctx=connect(r,X,k,ap)
    st,w,Bpos,se=make_state(C,roots,proof,X,k,ctx,z,plan)
    faces={}
    shapes=r.j(ap[33],"完整有效足板轮廓")
    for p in shapes["features"]:
        if p["properties"].get("profile")=="HPT_slot32":
            side=p["properties"]["physical_leg"]
            faces[side]=np.c_[ar(p["geometry"]["coordinates"][0][:-1])*.001,np.full(8,p["properties"]["z_contact_mm"]*.001)]
    tangent=start_readback(X,A,plan,k,a0,d0,C,proof,rotor)
    coords=prop_bounds(X,k,plan,proof)
    ir=np.array([coords[j]["E"] for j in range(2)])
    real=ar([P["E"] for P in roots])
    assert np.all(real>=ir[:,:,0]) and np.all(real<=ir[:,:,1])
    body_ref=ar(old["Q_pose_reference"]);sole_ref=ar(old["Q_sole_ref"])
    before=ar(X["foot"]);dif=real-before
    x0=before[:,0]-sole_ref[:,0];x1=real[:,0]-sole_ref[:,0]
    vmm=1000.*dif
    g0v=X["g"];g1v=1000*st["pressure_lowest_m"][0]
    d0v=X["d"];d1v=1000*abs(x1[1]-x1[0])
    mL0=20.+1000*x0[0];mL1=20.+1000*x1[0]
    mB0=20.-1000*(X["body"][0]-body_ref[0]);mB1=20.-1000*(st["body"][0]-body_ref[0])
    ee=np.max(np.abs(ir-real[:,:,None]),axis=2)
    tguard=proof["endpoint_chi_source_error_bound"]+proof["chi_Taylor_tail_rad"]+1e-12
    dzmat=max(np.linalg.norm(q) for q in faces["L"])*(tguard+2e-12)+2e-12
    # Preserve one nanometre source guard at start, and common material
    # material-coordinate upper bound even though horizontal heights cancel.
    G=1000*(before[0,2]-real[0,2]);Gerr=1000*(1e-9+ee[0,2]+dzmat)+1e-10
    Gbounds=[G-Gerr,G+Gerr]
    D=d0v-d1v
    Derr=1000*(2e-9+ee[0,0]+ee[1,0]+4e-9)+1e-10
    # Relative reference cancelled for the two respective endpoints; include
    # a separate loose allowance above despite nominal equal X reference.
    MB=mB1-mB0;MBerr=1e-9
    MF=mL1-mL0;MFerr=1000*(1e-9+ee[0,0])+1e-10
    sb=[MB-MBerr,MB+MBerr];sl=[MF-MFerr,MF+MFerr]
    bounds=[Gbounds,[D-Derr,D+Derr],sb,sl]
    val=[G,D,MB,MF]
    strong=min(min(x) for x in bounds)>0.
    def ratio(x,y):
        pairs=[a/b for a in x for b in y]
        return [np.nextafter(min(pairs),-np.inf),np.nextafter(max(pairs),np.inf)]
    ratios=dict(rho_actual=D/G,eta_actual=-(MB+MF)/G,rho_interval=ratio(bounds[1],Gbounds),
        eta_interval=ratio([-sb[1]-sl[1],-sb[0]-sl[0]],Gbounds),
        one_point_rho=B["comparisons"]["等收差且净恢复"]["rho"],old_same_rho_directional_advantage=26.188212981)
    contacts=[];issues=[];rolls=[]
    ppm=Bpos-ar(X["body"])[[0,1,5]]
    posed=ar(st["body"])
    refbody=(posed-body_ref)[[0,1,5]]
    refR=(bodyrot(posed)*bodyrot(body_ref).inv()).as_rotvec()
    startR=(bodyrot(X["body"])*bodyrot(body_ref).inv()).as_rotvec()
    physR=(bodyrot(posed)*bodyrot(X["body"]).inv()).as_rotvec()
    sourcebody=np.array([plan["fixed_full_input"][0]*.1/1000,plan["fixed_full_input"][1]*.1/1000])
    le=(roots[0]["E"]-roots[0]["C"])
    gamma=np.arctan2(-le[2],le[0]);delta_gamma=gamma-float(C["gamma"][0])
    err_pos=mx(ppm[[0,2]]-sourcebody)
    err_rot=mx(physR-plan["fixed_full_input"][3:6]*.1)
    err_pitch=abs(delta_gamma-plan["fixed_full_input"][2]*.1)
    if err_pos>1e-7 or max(err_rot,err_pitch)>1e-8:issues.append("独立输入偏移")
    win=dict(body_xyz_mm=1000*refbody,body_xyz_margin_mm=20-1000*abs(refbody),
            body_rotation_deg=np.rad2deg(refR),body_rotation_margin_deg=3-abs(np.rad2deg(refR)),
            foot_offset_world_mm=1000*(real-sole_ref),foot_margin_mm=20-abs(1000*(real-sole_ref)),
            body_Z_positive_margin_deg=3-np.rad2deg(refR[2]),body_Z_positive_consumed_deg=np.rad2deg(refR[2]-startR[2]),
            motor_margin_deg=49-abs(st["motor_deg"]),theta_margin_deg=10-abs(st["theta_deg"]-90),
            ankle_RPY_margin_deg=ar([30,110,.05])-abs(np.rad2deg(st["angles"])),conservative_frozen_numeric_guard=0.00005)
    for lbl in ("body_xyz_margin_mm","body_rotation_margin_deg","foot_margin_mm","motor_margin_deg","theta_margin_deg","ankle_RPY_margin_deg"):
        if np.min(win[lbl])<=win["conservative_frozen_numeric_guard"]:issues.append(lbl)
    fds,kine,Nok=proxy_rows(z,st,ctx,X)
    if not Nok:issues.append("N16分支／空间原代理")
    eta_t,sigma,_=z.m.hp.u.s.phase_margin(st)
    if min(eta_t)<=.012 or np.min(sigma)<=.001 or np.min(st["st"]["xyz"][:,:3,2])<=.00695:issues.append("原腿分支或地面界")
    ang_err=mx(st["orientation"][:,2]-UP)
    if ang_err>=1e-8:issues.append("足板法向")
    assert [len(q["contact_xyz_m"]) for q in w]==[1,4,1,4]
    for j,pack in enumerate(w):
        if pack["wheel"]!=RNAMES[j]:issues.append("轮键")
        loc=coords[j//2]["W" if j%2==0 else "A"][2]
        lohi=np.array(loc)-pack["radius"]+np.array([-1e-9,1e-9])
        mins=max(abs(lohi[0]),abs(lohi[1]))
        if j in KEEP and mins>=1e-7 or j==1 and lohi[0]<=0:issues.append("K012 地面")
        ax=ar(pack["axis"])
        border=[ar(pack["center"])-pack["radius"]*UP+xx*ax for xx in (-.014,.014)] if j%2==0 else []
        contacts.append(dict(key=RNAMES[j],center=pack["center"],axis=ax,geometry_bounds_m=lohi,
            signed_rim_heights_m=[t[2] for t in border],tread_positions_m=pack["contact_xyz_m"],
            force_slots=1 if j%2==0 else (4 if j==3 else 0),
            mode="正隙、零载" if j==1 else "保持零隙",shaft_phase_start=X["phase"][RNAMES[j]],
            shaft_angle_delta_rad=rotor[j]))
    phases={RNAMES[j]:X["phase"][RNAMES[j]]+rotor[j] if j in KEEP else None for j in range(4)}
    # WA-L archived absolute phase is unspecified; the relative increment
    # is exactly zero as commanded. Its host still moves.
    material=[]
    for j,side in enumerate("LR"):
        E0=faces[side]+before[j]
        E1=faces[side]@se[j].T+real[j]
        delta=E0[:,2]-E1[:,2]
        material.append(dict(side=side,local_m=faces[side],old_world_m=E0,new_world_m=E1,all_lower_point_delta_mm=1000*delta,
            minimum_mm=1000*min(delta),highest_point_mm=1000*(max(E0[:,2])-max(E1[:,2])),reference_point_mm=-vmm[j][2],
            pitch_deg=0.,roll_deg=0.,sole_world_yaw_rad=proof["chi_end_rad"] if j==0 else 0.))
    assert abs(material[0]["minimum_mm"]-G)<1e-12
    if not strong:issues.append("四项实得改善未取正下界")
    if Nok:
        arc=analytical_arc(X,st,roots,k,proof,fds,ctx,phases)
        crank=np.r_[tuple(f["angle_deg"] for f in fds)].ravel()
    else:arc=dict(pass_=False,reason="端点N16代理／分支未通过");crank=None
    leg_res=[]
    for V in roots:
        leg_res.extend([np.linalg.norm(V[m]-V[n])-k[d] for m,n,d in
                       (("O","C","OC"),("O","D","OD"),("D","P","DP"),("C","P","CP"),("C","E","CE"))])
    if mx(leg_res)>=5e-5:issues.append("闭环物理残差")
    for i in range(2):
        if not (coords[i]["Cdisc"][0]>0 and coords[i]["Ddisc"][0]>0):issues.append("闭式根误差跨界")
    secant=dict(foot_world_mm=vmm,foot_world_minus_first_order_mm=vmm-.1*1000*ar([q["E"] for q in d0]),
                phase_delta_rad=rotor,phase_minus_first_order_rad=rotor-.1*ar(tangent["physical_24"][20:]),
                left_finite_sole_yaw_rad=proof["chi_end_rad"],body_Y_second_order_mm=1000*ppm[1],
                delta_gamma_rad=delta_gamma,
                note="左主轮横向初始速度为零，但物理髋心Y随 1−cosψ 变化。唯一解的χ首项二阶。")
    result=dict(key=KEY,only_mode="K012",pass_=not issues,issues=issues,s=17/1024,lambda_target=.1,
        body=posed,motion_world_mm=1000*ppm,motion_world_rotation_rad=physR,body_world_ref_m=body_ref,
        feet_world_m=real,window=win,model_points=roots,end_wheels=w,material=material,root_bounds=coords,
        upper_motor_deg=st["motor_deg"],theta_deg=st["theta_deg"],local_ankle_deg=np.rad2deg(st["angles"]),
        N16_angle_deg=crank,origin_N16_angle_deg=X["cranks"],left_sole_yaw_rad=proof["chi_end_rad"],
        N16_proxies=kine,old_leg_root_key=X["root"],leg_closure_max_m=mx(leg_res),tangent=tangent,endpoint_secants=secant,
        position_input_error_m=err_pos,rotation_input_error_rad=err_rot,CPE_pitch_err_rad=err_pitch,
        starting_quantities=[g0v,d0v,mB0,mL0],target_quantities=[g1v,d1v,mB1,mL1],
        improvement_keys=["left_full_material_face_drop","dual_foot_X_difference_shrink","body_plus_X_recover","left_minus_X_recover"],
        improvements_mm=val,conservative_intervals_mm=bounds,ratios=ratios,contacts=contacts,
        nominal_phases=phases,WA_L_relative_phase_increment_rad=0,arc=arc,proof=proof,
        residual_senses="先核端点，解析接续覆盖K012与无滑。沿途载荷及代理仅有端点数据。",
        math_rounding="档案双端独立标量保护。+X一项的公共坐标基准严格抵消，独立输入率按签批源冻结。")
    out("B_唯一端点四项改善与滚动.json",result)
    return result,z,edge,ctx,st,fds

