"""Run the approved package gates, then publish the comparison."""
from extend import *

def at_q(q,u,k,legacy,z,ctx):
    ep=base_geometry(q)
    p=arr(q["endpoint_body"])
    pts=[{key:arr(y) for key,y in q0.items()} for q0 in q["stations"][1]]
    angles=[math.atan2(-(x["E"]-x["C"])[2],(x["E"]-x["C"])[0]) for x in pts]
    st=legacy.assembled(pts,arr(angles),k,p,ctx[1][0],z.m)
    crank=z.m.foot_geometry(st,ctx[-1],False)
    assert all(x["k"]["stop"] is None for x in crank)
    assert mx(st["motor_deg"]-q["secant"]["leg_angles_deg"])<1e-10
    assert mx(np.r_[tuple(x["angle_deg"] for x in crank)].ravel()-q["secant"]["curve_angles_deg"])<1e-10
    ref=arr(u["pose_reference"]);fr=arr(u["sole_reference"])
    actual=w_in_q=z.all_wheels(st,ctx[1][0])
    for a,b in zip(actual,q["actual"]["wheel_geom"]):
        assert a["wheel"]==b["wheel"] and mx(a["center"]-b["center"])<1e-12 and mx(a["axis"]-b["axis"])<1e-12
    bias=dict(pose=(p-ref)[[0,1,5]],rot=np.rad2deg((mat(p)*mat(ref).inv()).as_rotvec()),feet=st["stance"]-fr,
              d=q["raw_improvement"]["d1_mm"])
    return ep,p,st,crank,w_in_q,bias

def vector(v):
    return dict(v0=np.array([v[0]*.001,0.,v[1]*.001]))

def derivative(v,p,ep,k,legacy,st,crank,W,bias):
    beta=np.array([v[2],0.])
    independent=dict(body_start=p,**vector(v))
    # Signed legacy closed form is evaluated at the existing Q only.
    h=[];leg=[];ank=[];point_rates=[];qdot=[];material=[];foot=[];errors=[];rotor={}
    for i in range(2):
        T=legacy.terms(i,0.,independent,k,ep)
        part=legacy.closure_oracle(i,independent,k,ep,T)
        if i==0 and v[2] != .04:
            fold=legacy.closure_oracle(i,dict(v0=np.zeros(3)),k,ep,T)
            part={name:arr(x)+(v[2]/.04-1)*arr(fold[name]) for name,x in part.items()}
        point_rates.append({name:aug(part[name],0.) for name in ("C","D","E","W","A")})
        C=point_rates[-1]["C"];D=point_rates[-1]["D"];E=point_rates[-1]["E"]
        point_rates[-1]["P"]=C+k["CP"]/k["CE"]*(E-C)
        qj=np.r_[[part["phase"][0],0.,part["phase"][1],0.]]
        qdot.extend(qj)
        leg.extend(np.repeat(np.rad2deg(qj[[0,2]]),2))
        f=crank[i]; rr=f["Jp"][:,0]*beta[i];ank.extend(np.rad2deg(rr))
        assert mx(f["k"]["B_m_rad"]*(rr/f["g"]["axis_sign"])-f["k"]["A_m_rad"][:,0]*beta[i])<1e-12
        foot.append(E)
        jac=st["st"]["J"][i];omega=st["st"]["AA"][i]@qj
        omega_target=UNIT*beta[i]
        errors.append(mx(omega-omega_target))
        for zn,name in enumerate(("C","D","P","E","W","A")):
            errors.append(mx(jac[zn]@qj+independent["v0"]-point_rates[-1][name])/.1)
        for ww,name in ((2*i,"W"),(2*i+1,"A")):
            w=W[ww];center_rate=point_rates[-1][name]
            assert mx(w["axis"]+UNIT)<1e-12
            if ww in KEEP:
                spin=center_rate@np.cross(w["axis"],UP)/w["radius"]-omega@w["axis"]
                rotor[w["wheel"]]=spin
                for j,x in enumerate(w["contact_xyz_m"]):
                    slip=center_rate+np.cross(omega+spin*w["axis"],x-w["center"])
                    material.append(dict(wheel=w["wheel"],tread_point=j,normal_roll_lateral=arr([UP,w["longitudinal"],w["lateral"]])@slip))
                    errors.append(mx(slip)/.1)
            else:rotor[w["wheel"]]=None
    foot=arr(foot)
    rates=dict(body=independent["v0"],beta=beta,landmarks=point_rates,legs=arr(leg),cranks=arr(ank),
               b=1000*(foot[0,0]-foot[1,0]))
    a=-1000*foot[0,2];b=rates["b"]
    mean=500*(foot[0,0]+foot[1,0])
    raw=np.r_[rates["body"],np.zeros(3),qdot,0.,beta[0],0.,0.,beta[1],0.,
              [rotor[w] if rotor[w] is not None else 0. for w in WHEELS]]
    margins=first_controls(st,k,bias,rates,crank,foot,W,legacy,0.)
    assert len(raw)==24
    return dict(v=v.copy(),a=a,b=b,c=v[0],mean_rate=mean,foot_mm=foot*1000,body_mm=rates["body"]*1000,
              wheel_phase_rate=rotor,foot_world_normal_rate=[0.,0.],
              wheel_material_velocity_mps=material,raw_24=raw,scaled_block_residual=max(errors),
              margins=margins,shaft_deg=np.r_[leg,ank],rate_bounds=dict(a=[a-AERR,a+AERR],b=[b-AERR,b+AERR],
              guard=AERR,method="50位同点闭式导数区间核对，此外保留对原约束的解析雅可比回代"),
              spatial_load_scope="具名空间净距及十二轴载荷按节点核验。横桥固定于CPE的既有未分离证据保持。")

def derivative_box(v,ep,p,k):
    # Endpoint arithmetic/input uncertainty only, no perturbed pose evaluation.
    def pad(x):return iv.mpf(float(x))+iv.mpf([-2e-12,2e-12])
    aa=[]
    for j in range(2):
        cx,cz=map(pad,ep[j]["ce"])
        w=pad(k["w"])
        C_z=pad(ep[j]["rmain"])-pad(p[5])-w*cz
        C_x=-iv.sqrt(pad(k["OC"])**2-C_z**2)
        xb,zb=pad(v[0]*.001),pad(v[1]*.001)
        beta=iv.mpf(float(v[2] if j==0 else 0.))
        dvx=beta*cz;dvz=-beta*cx
        C_zp=-zb-w*dvz
        C_xp=-C_z*C_zp/C_x
        aa.append([(xb+C_xp+dvx)*1000,(1-w)*dvz*1000])
    return dict(a=scalar_box(-aa[0][1]),b=scalar_box(aa[0][0]-aa[1][0]),mean=scalar_box((aa[0][0]+aa[1][0])/2),
                foot_x=[scalar_box(a[0]) for a in aa])

def package_a(v,refs,q,u,loads,win,k,legacy,z,edge,ctx):
    import extend
    extend.legacy_df=z.m.df
    ep,p,st,cranks,wheels,bias=at_q(q,u,k,legacy,z,ctx)
    def go(rate):return derivative(arr(rate),p,ep,k,legacy,st,cranks,wheels,bias)
    jx,jz,jb=[go(x) for x in np.eye(3)]
    J=np.array([[x[key]*sign for x in (jx,jz,jb)] for key,sign in (("a",-1),("b",-1),("mean_rate",1))])
    assert mx(J[:,0]-[0,0,1])<1e-12
    r=arr([u["v0"][0]*1000,u["v0"][2]*1000,.04])
    z_box=derivative_box([0,1,0],ep,p,k)["b"]
    assert z_box[0]*z_box[1]>0
    pz=(.5*(J[1]@r)-J[1,2]*.04)/J[1,1]
    pp=arr([-(J[2,1]*pz+J[2,2]*.04)/J[2,0],pz,.04])
    assert abs(J[1]@pp-.5*(J[1]@r))<1e-12 and abs(J[2]@pp)<1e-12
    dirs={}
    ratios=lambda c,g:[np.nextafter(min(x/y for x in c for y in g),-np.inf),
                       np.nextafter(max(x/y for x in c for y in g),np.inf)]
    for key,vec_ in zip("RXP",(r,r*[.5,1,1],pp)):
        d=go(vec_)
        expect=J@vec_
        nominal=np.array([-d["a"],-d["b"],d["mean_rate"]])
        ec=derivative_box(vec_,ep,p,k)
        for nm in ("a","b"):
            assert ec[nm][0]<=d[nm]<=ec[nm][1] and max(abs(x-d[nm]) for x in ec[nm])<AERR,(nm,key,ec[nm],d[nm])
        assert mx(nominal-expect)<1e-10 and d["scaled_block_residual"]<1e-8
        assert d["a"]-AERR>0 and d["b"]-AERR>0
        d["analytic_input_vs_tangent_error"]=mx(nominal-expect)
        d["outward_rate_evaluation"]=ec
        d["X_per_g"]=d["c"]/d["a"]
        d["X_per_g_bound"]=ratios([d["c"]-AERR,d["c"]+AERR],d["rate_bounds"]["a"])
        d["d_per_g"]=d["b"]/d["a"]
        d["foot_X_per_g"]=d["foot_mm"][:,0]/d["a"]
        candidates=[]
        for bound in d["margins"]:
            assert bound["lower"]>0
            if bound["upper"]>AERR*1.001: # exact constants or verified moving away do not bound t
                x=bound["lower"]*(d["a"]-AERR)/bound["upper"]
                bound["H_limit_mm"]=x
                candidates.append(dict(key=bound["key"],H_limit_mm=x,t_limit=bound["lower"]/bound["upper"]))
        d["predicted_edges"]=sorted(candidates,key=lambda x:x["H_limit_mm"])
        dirs[key]=d
    R=dirs["R"]["X_per_g_bound"]
    eligible=[x for x in ("X","P") if dirs[x]["X_per_g_bound"][1]<R[0]]
    if len(eligible)==2:
        a,b=[dirs[x]["X_per_g_bound"] for x in eligible]
        assert a[1]<b[0] or b[1]<a[0], "Implement signed tie-break if applicable"
    selected=["R"]+sorted(eligible,key=lambda x:dirs[x]["X_per_g_bound"][1])[:1]
    H=min(G0,.5*min((e["H_limit_mm"] for route in selected for e in dirs[route]["predicted_edges"]),default=2*G0))
    assert H>10*PERR
    targets={key:dict(Half=H/(2*dirs[key]["a"]),End=H/dirs[key]["a"]) for key in selected}
    v.finish()
    card=dict(Q=q["key"],s=q["s"],Q_g_mm=q["raw_improvement"]["g1_mm"],Q_d_mm=q["raw_improvement"]["d1_mm"],
              task_SHA256=SEAL,task_bytes=14811,refs=[str(p) for p in refs],
              Q_X_margin_mm=q["roundtrip"]["endpoint_absolute_window_values"]["body_margin_world_mm"][0],
              Q_wheel_lower_N=loads["results"][0]["lower_N"],Q_12_axis_margin=loads["results"][0]["controls"],
              Q_body=p,Q_feet=st["stance"],Q_pose_reference=u["pose_reference"],Q_sole_ref=u["sole_reference"],
              Jacobian_g_d_mean=J,X_column_identity=[0,0,1],P_z_denominator_bound=[-z_box[1],-z_box[0]],
              directions=dirs,selected=selected,selected_reason="R 基准，较低且可区分的 c/a 上界者获挑战槽。未获选路线无阶段 B 试点。",
              targets_t=targets,H_mm=H,H_limit_mm=G0,
              predicted_limiting_selected=min((r["predicted_edges"][0]|{"direction":k} for k,r in dirs.items() if k in selected),key=lambda x:x["H_limit_mm"]),
              method="两圆原符号闭式与N16归档闭式。解析不重试。C IPM；D DS；仅同点数值异常可重试一次。",
              A_calls=0,A_new_poses=0,closed_prior_unused=10,inputs=list(v.actual.values()))
    out("A_签批回归与路线冻结.json",card)
    print("A",selected,H,[(x,dirs[x]["X_per_g"],dirs[x]["predicted_edges"][0]) for x in dirs],flush=True)
    return card,ep,st,cranks,wheels

if __name__=="__main__":
    package_a(*load_inputs())

