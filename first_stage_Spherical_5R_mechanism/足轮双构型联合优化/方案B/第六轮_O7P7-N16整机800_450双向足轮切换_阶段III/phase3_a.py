"""Read-only A. Preserve four separate wheel cards and the 063.5 force endpoints."""
from phase3 import *
from phase2_d import independent as foot_independent

def extent_audit(ctx,e,w):
    models=m.foot_geometry(w,ctx[-1],True)
    original=source1("A_C_450")
    data=[]
    for i,side in enumerate("LR"):
        box=models[i]["space"]["structure"]
        old=original["geometry"]["feet"][i]["spatial"]["structure"]
        g,q=models[i]["g"],models[i]["f"]
        ev,_,props=m.cd.obstacle_list(g,q,models[1-i]["g"])
        expected=g["F"]+.008*g["nw"]
        root=np.asarray(box["point_comp_mm"])*.001
        test=ev(root[None,:])[box["obstacle"]][0]*1000.
        assert maxabs(root-expected)<1e-12 and abs(test-2.)<1e-8
        assert abs(old["residual_proxy_lower_mm"]-box["residual_proxy_lower_mm"])<1e-9
        assert maxabs(np.asarray(old["point_comp_mm"])-box["point_comp_mm"])<1e-9
        rail=next(o for o in props if o[0]==box["obstacle"])
        data.append(dict(side=side,source="A_C_450",feature=box,centerline_sdf_explicit_mm=test,
                         feature_local_comp_m=root,world_witness_point=q["Ep"]+q["R"]@root,
                         obstacle_cylinder=rail,actual_CPE_native_axis_m=g["oC"],
                         active_endpoints=[224,228,230,234], nominal_pad_total_mm=10.,
                         classification="包络未分离",reason="代理外半径与横桥根点名义距离相等。采样包界跨零。具名横桥实体及该接合面定义缺证。",
                         design_contact_permission="只保留原夹持斑定义，横桥根点未被批准为正常设计接触",
                         native_interference_evidence=False))
    return data

def wheels_audit(ctx,e,w):
    native=m.rows(NATIVE)
    stock=j(ADR)["stock_mm"]
    a0=all_wheels(e,ctx[1][0])
    a1=all_wheels(w,ctx[1][0])
    res=[]
    asmb=[]
    for q,p in zip(a0,a1):
        side=q["side"]
        root=next(x for x in native if x["side"]==side)
        idx=int(side=="R")
        for k,src in [("mainwheel",root)]:
            orig=np.asarray(json.loads(src["wheel_NATIVE_oriented_axis"]))
            assert maxabs(np.cross(orig,q["axis"]))<1e-12
        ss=[]
        for st,h in zip((e,w),(q,p)):
            hand=m.hp.jm.rigid(st)[side]
            rigid=np.asarray(hand["CPE"]["R_world_from_local"])
            loc=rigid.T@h["axis"]
            center=rigid.T@(h["center"]-hand["CPE"]["origin_world_m"])
            ss.append([center,loc])
        assert maxabs(ss[0][0]-ss[1][0])<1e-9 and maxabs(ss[0][1]-ss[1][1])<1e-9
        main=q["role"]==1
        chosen="独立自转＋驱动需求对照；零矩自由滚动仅作理想参考" if main else "分带转子与共同横销的概念自转轴；理想自由轴。轴承、连续通轴实际装配及制动待证"
        res.append(dict(wheel=q["wheel"],physical_side=side,host="CPE轮架",host_center_m=ss[0][0],host_axis=ss[0][1],
             E0=q,wheel450=p,primary=main,axis_sign_definition="与原生 E0 主轮相同向；辅轮按本侧档内圆柱轴标号并追 CPE 变换",
             shaft_source=str(NATIVE) if main else str(ADR),shaft_proxy_mm=None if main else stock["aux_pin"],
             tyre_proxy_mm=None if main else stock["aux_rotor"],drive_reference="旧 r62_model 主轮拟定 ±4 N·m 对照；实际驱动／回灌／制动曲线未知" if main else None,
             rotating_model=chosen,actual_brake_capacity=None,actual_rolling_resistance=None,
             steering_evidence=None,turning_model="无转向增量，固定宿主轴",
             tyre_mu_verified=None,phase_origin="本轮名义记录用 E0 或 450 冻结快照作为各方向 φ=0；实物绝对相位待证",
             positive_rolling_direction="a×n",
             radius_m=q["radius"],theta_formula="a·[Σ((c−O)×f)] + τdrive_or_brake = 0，支架反作用反号。"))
    return res

def replay_wheel(ctx,w,cards):
    old=source1("A_C_450")
    fc=m.foot_geometry(w,ctx[-1],True)
    P=m.prepare(w,ctx,fc,("WA","WA"))
    x=np.r_[np.asarray(old["points_N"]).ravel(),0.]
    met=m.evaluate(P,x)
    assert met["pass_"] and maxabs(np.array(old["metrics"]["torque"])-met["torque"])<1e-6
    res=[]
    for c in cards:
        q=c["wheel450"]
        inds=np.flatnonzero((P["legs"]==int(q["side"]=="R"))&(P["roles"]==q["role"]))
        nums=x[:-1].reshape(-1,3)[inds]
        resultant=nums.sum(axis=0)
        mm=np.cross(P["xyz"][inds]-q["center"],nums).sum(axis=0)
        tau=-q["axis"]@mm
        res.append(dict(wheel=q["wheel"],xyz=P["xyz"][inds],forces=nums,moment_on_wheel_at_center_Nm=mm,
                        output_required_Nm=tau,host_reaction_Nm=-tau,force_world_N=resultant,
                        positive_normal_N=resultant[2],mu_required=np.linalg.norm(resultant[:2])/resultant[2],
                        free_axis_equilibrium_within_1e6Nm=abs(tau)<=1e-6,aux10=(resultant[2]>=10.-1e-7) if q["role"]==2 else None))
    stances=np.asarray(w["stance"])
    R=np.asarray(w["orientation"])
    rule=old["geometry"]
    gap=(np.array(met["foot_gaps_m"])*1000).ravel()
    assert maxabs(stances[:,:2]-rule["foot_xy_m"])<1e-7 and maxabs(R-rule["foot_R"])<1e-8
    return dict(source="A_C_450 reconstructed handoff",pose=body_pose(w),stance=stances,sole_R=R,lift_mm=gap,
                margin20_mm=min(gap)-20.,margin39_mm=min(gap)-39.,
                angle_leg_deg=w["motor_deg"],theta_deg=w["theta_deg"],torque=met["torque"],wheels=res,
                complete=met,free_axis_preview="主轮切向仅约1.2e-8 N，额定未知。严格零切向独立端点静力另检。")
def handover(ctx,side):
    s1=source1(f"B_{side}_063.50_加密")
    s2=phase2_key(side,"63p5")
    st,h,anchor=nr.key_state(ctx,side,63.5,np.array(s1["pose"]))
    p,why,_,_,_=nr.problem(ctx,side,63.5,np.array(s1["pose"]),normal=s1["normal_target"])
    assert p is not None,why
    I=np.array(s1["metrics"]["slot_contact_force"])
    II=np.array(s2["contact"]["grid"])
    dx=I-II
    at=np.unravel_index(abs(dx).argmax(),dx.shape)
    x1=np.r_[I[p["cell"]].ravel(),0.]
    x2=np.r_[II[p["cell"]].ravel(),0.]
    fixed_pose=maxabs(np.asarray(s1["pose"])-s2["x_world_m_rad"])
    source_xyz_1=np.asarray(s1["metrics"]["contact_xyz_m"])
    source_xyz_2=np.asarray(s2["result"]["contact_xyz_m"])
    fcoord=max(maxabs(source_xyz_1-source_xyz_2),maxabs(p["xyz"]-source_xyz_1))
    orig=np.asarray(s1["cg_m"])
    exact=m.evaluate(p,x1)
    z1=foot_independent(p,x1)
    z2=foot_independent(p,x2)
    y1=a2.contact_checks(p,x1)
    y2=a2.contact_checks(p,x2)
    e1,e2=exact,m.evaluate(p,x2)
    weak=np.array([np.sum(I[:720,2]),np.sum(I[720:,2])])
    area=np.tile(m.hp.CELLDATA["HPT_slot32"][1],2)
    required=np.r_[p["b"]]
    mat_bounds=max(maxabs(p["eq"]@x1-required),maxabs(p["eq"]@x2-required))
    ub_bounds=max(np.max(p["ub"]@x1-p["u"],initial=0.),np.max(p["ub"]@x2-p["u"],initial=0.))
    def eq_support(z):
        return [u for w in z["world"].values() for u in w["wrench_balance"]]
    w_delta=max(maxabs(eq_support(z1)),maxabs(eq_support(z2)))
    sides=[]
    for i in range(2):
        y=slice(i*720,(i+1)*720)
        li=[float(np.sum(A[y,2])) for A in (I,II)]
        sides.append(dict(side="LR"[i],phase_I=li[0],phase_II=li[1],positive_CoP_denominator_lower_N=min(li)-1e-8))
    threshold_pass=bool(fixed_pose<1e-9 and fcoord<1e-7 and maxabs(dx)>1.999999 and maxabs(dx)<2.000001 and
          e1["pass_"] and e2["pass_"] and z1["passed"] and z2["passed"] and w_delta<=1e-6 and mat_bounds<=1e-5 and ub_bounds<=1e-7
          and maxabs(orig-p["mass"][1]["CG_m"])<1e-9 and maxabs(I[area==0.])==maxabs(II[area==0.])==0. and
          all(v["positive_CoP_denominator_lower_N"]>0 for v in sides) and maxabs(weak-np.array([v["phase_II"] for v in sides]))<1e-7)
    return dict(side=side,passed=threshold_pass,pose=s1["pose"],same_pose_error=fixed_pose,point_error_m=fcoord,
         source_keys=[s1["token"],f"C_{side}_接续_63p5"],source_grids=[I,II],active_points_m=p["xyz"],areas_mm2=area*1e6,
         abs_largest_delta=maxabs(dx),control_cell_physical="LR"[at[0]//720],control_grid_index=at[0]%720,
         cell_component="XYZ"[at[1]],control_grid_values_N=[I[at],II[at]],
         loads=sides,force_moment_operator_eq_max=mat_bounds,linear_ub_violation=ub_bounds,independent_local_max=w_delta,
         trajectories="固定姿态同接触图的 f(lambda)=(1-lambda)I+lambda*II，凸条件逐项逐端点传播",
         contact_source=[dict(pressure=y["max_pressure"],max_facet=y["max_face"],zero_unloaded_max=y["force_without_normal_max_N"]) for y in (y1,y2)],
         independent_interface=[z1,z2],torque_endpoints=[e1["torque"],e2["torque"]],
         minimum_capacity_margin=min(min(e1["margin"]),min(e2["margin"])), 
         scope="零行程交接；前后运动仍仅有限样点。自应力实际分配未知，不外推。")
def pre_A():
    sealed,info=validate_inputs()
    c=context()
    e,w=two_endpoint(c)
    original=source1("A_C_000")
    bridge=extent_audit(c,e,w)
    cards=wheels_audit(c,e,w)
    wr=replay_wheel(c,w,cards)
    steps=[handover(c,s) for s in "LR"]
    assert original["passed"] and maxabs(np.asarray(original["metrics"]["force_world_by_contact_role"])[:,0,2]-73.575)<1e-6
    save("A_450横桥空间证据.json",bridge)
    save("A_四轮物理卡.json",cards)
    save("A_450端点原键重建.json",wr)
    save("A_063点5跨版本全格力及凸组合.json",steps)
    dep=check_actual(sealed)
    save("A0_输入指纹与前置调用账.json",dict(**info,actual=dep,prior_inventory=list(sealed.values()),
              mode="只读指纹→A端点回放，新增求解0次",stage_sources={p.name:sha(p) for p in OUT.glob("phase3*.py")},
              release_for_conditional_independent_fragments=True,zero_call=True))
    save("A_放行决策.json",dict(common_E0=True,endpoint450_numeric=True,bridge="包络未分离",
        axes="主轮有E0原生证据；辅助轮有两侧原模型同轴、轴销概念和刚性分带数据，实际支承自由度/制动未知",
        handover={h["side"]:h["passed"] for h in steps},executable_solid_endpoint=None,conditional_analysis=True))
    print("A0 deps",len(dep),"A3",[(h["side"],h["passed"],h["abs_largest_delta"]) for h in steps])

if __name__=="__main__":
    pre_A()
