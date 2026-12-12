"""Complete analytic half-line and signed window recovery from the archived X_End."""
from linear import *

def build_coefficients(X,k,m):
    sides=rate_coeff(X["position_reconstructed"],k)
    L,R=sides
    xL=L["k"];xR=R["k"];K=xR-xL;A=L["A"];f=L["f"]
    # All point coordinates were recorded at X_End. Use outward arithmetic
    # with a 1 nm guard for the archived closed-form point coordinates.
    pp=[coords(p) for p in X["position_reconstructed"]]
    ivk=[];ivs=[]
    for p in pp:
        v=[interval(p["E"][a],GEO_PAD)-interval(p["C"][a],GEO_PAD) for a in (0,2)]
        c=[interval(p["C"][a],GEO_PAD)-interval(p["O"][a],GEO_PAD) for a in (0,2)]
        ivk.append(c[1]/c[0]);ivs.append(v)
    w=interval(k["w"],GEO_PAD)
    AA=1000*(1-w)*ivs[0][0]
    FF=1000*(ivs[0][1]-w*ivk[0]*ivs[0][0])
    KK=ivk[1]-ivk[0]
    J_compare=np.stack((np.array([0,0,-A]),np.array([0,K,-f]),np.array([0,xL,f])))
    J_read=np.vstack((m["ground_gap_mm_rate"],m["relative_d_mm_rate"],m["S_rate_mm"]))
    assert maxabs(J_compare-J_read)<1e-10
    assert min(outer(AA))>0 and max(outer(FF))<0 and min(outer(KK))>0 and min(outer(ivk[0]))>0
    return (dict(L=xL,R=xR,K=K,A=A,f=f,intervals=dict(kL=outer(ivk[0]),kR=outer(ivk[1]),K=outer(KK),A=outer(AA),f=outer(FF))),
      (ivk[0],ivk[1],KK,AA,FF))

def iv_direct(a):return iv.mpf(a)
def safe_values(J,c,box,v,exact_x_ref=None):
    KL,KR,K,A,f=box
    p,z,beta=v
    pos=(iv.mpf(float(beta))*A)
    ss=-bsub(KL,z,f,beta)
    bb=-iv.mpf(float(z))*K+iv.mpf(float(beta))*f
    assert min(outer(pos))>0
    rate=J@v
    aa=c["A"]*beta
    rho=-(c["K"]*z-c["f"]*beta)/aa
    e=-(c["L"]*z+c["f"]*beta)/aa
    left_eta=-rate[0]/aa
    body_eta=p/aa
    maxerr=abs(body_eta+left_eta-e)
    assert maxerr<1e-10
    return dict(input=v,a_mm=aa,a_mm_bound=outer(pos),b_mm=aa*rho,b_mm_bound=outer(bb),
                eta_B=body_eta,eta_L=left_eta,eta_S=e,rho=rho,etaS_bound=outer(ss/pos),rho_bound=outer(bb/pos),
                S_rate_mm=-e*aa,eta_sum_numeric_error=maxerr,eta_sum_symbolic="(p−p−kL·z−f·β)/a",
                a_goal="1 mm/单位进度" if exact_x_ref is None else "归档同点 X 原尺度",sole_rates_world_mm=rate.reshape(2,3),
                coefficient_error_source="冻结坐标闭式复核保护，非制造误差")

def bsub(A,x,B,y):return A*iv.mpf(float(x))+B*iv.mpf(float(y))

def zero_limits(margins,model,X,dirs):
    # Columns are derivatives wrt [p (world X mm), z (world Z mm), beta rad].
    rows=[]
    def add(point,kind,id,unit,m,vel,activity="内点",remark="",margin_guard=MARGIN_PAD):
        if vel is not None:
            vel=arr(vel).copy()
            assert abs(vel[0]-round(vel[0]))<1e-11,(point,id,vel)
            vel[0]=round(vel[0])
        rows.append(dict(point=point,kind=kind,id=id,unit=unit,m=m,m_lower=m-margin_guard if isinstance(m,float) else m,
            margin_guard=margin_guard if isinstance(m,float) else None,coeff_X_Z_beta=vel,activity=activity,remark=remark))
    def paired(point,kind,id,unit,err,lim,vel,rem=""):
        for side in (1.,-1.):
            add(point,kind,id+("+" if side==1 else "-"),unit,float(lim-side*err),-side*vel,remark=rem)
    for i,x in enumerate("XYZ"):
        paired("机身","位置",x,"mm",margins["e_body_mm"][i],20.,np.eye(3)[[0,2,1][i]] if i!=1 else np.zeros(3))
    for i,x in enumerate("XYZ"):
        paired("机身","旋转对数",x,"deg",X["ref_offsets"]["body_rotation_deg"][i],3.,np.zeros(3),"冻结机身方向和参考")
    for i,name in enumerate("LR"):
        for j,k in enumerate("XYZ"):
            paired(name+"足","位置",k,"mm",margins["e_feet_mm"][i,j],20.,model["foot_xyz_mm_rate"][3*i+j])
        for j,k in enumerate(("Roll","Pitch","Yaw")):
            limit=[30.,110.,.05][j]
            x=math.degrees(model["legs"][i]["n16"]["pitch"]) if j==1 else 0.
            rate=np.array([0.,0.,math.degrees(1.) if (j==1 and i==0) else 0.])
            paired(name+"踝","姿态",k,"deg",x,limit,rate,"足面和锁定相对 Yaw 固定")
        for j in range(2):
            paired(name,"上部极角",f"theta{j+1}−90","deg",0.,10.,np.zeros(3),"平面族 θ 恒为 90°")
        m0=X["foot_gaps_mm"][i]
        add(name+"足","地面","最低材料面","mm",float(m0),model["foot_xyz_mm_rate"][i*3+2],remark="同侧八个材料极点并列，水平刚体同高同速")
        for label in ("C","D","P"):
            ref0=X["position_reconstructed"][i][label][2]*1000-6.95
            add(name+"腿","杆与地面代理",label,"mm",float(ref0),1000*model["legs"][i]["points"][label][2])
        p=model["legs"][i]["pose"];C,D,P=(p[k] for k in ("C","D","P"))
        r=model["legs"][i]["points"]
        u=C-P;v=D-P
        cross=np.cross(u,v)
        sine=np.linalg.norm(cross)/(np.linalg.norm(u)*np.linalg.norm(v))
        du=(r["C"]-r["P"]).T;dv=(r["D"]-r["P"]).T
        slope=(np.cross(du,v)+np.cross(u,dv))@cross/np.linalg.norm(cross)**2*sine
        add(name+"腿","传动下限","下部折叠正弦","1",float(sine-.012),slope)
        for k,value in enumerate(X["geometry_constraints"]["upper_singular"][i]):
            add(name+"腿","传动下限","上部奇异值"+str(k+1),"1",float(value),np.zeros(3),remark="原球面参数，θ恒定")
        add(name+"腿","分支","OC 原负根","mm",float(1000*(p["O"][0]-C[0])),1000*(r["O"]-r["C"])[0])
        rel=P-p["O"];length=np.linalg.norm(rel)
        speed=rel/length@(r["P"]-r["O"])*1000.
        dp=np.linalg.norm(P-D);od=np.linalg.norm(D-p["O"])
        add(name+"腿","分支","OD/DP 近相切余量","mm",float((length-abs(dp-od))*1000),speed)
        add(name+"腿","分支","OD/DP 远相切余量","mm",float((dp+od-length)*1000),-speed)
        f=model["legs"][i]["n16"];B=f["B"]
        # Crank-angle chart half-turn is merely an unwrap branch. Hardware
        # mechanical stop is kept separately unmeasured.
        for j in range(2):
            vdot=model["full_axis_rates_deg"][8+2*i+j]*f["axis_sign"][j]*DEG
            d0=f["D"][j,:,0]; thp=f["t_beta"][j]
            nd=(d0-f["spread"][j]*thp)/np.linalg.norm(f["eyes"][j]-f["crank"][j])
            Bp=nd@f["spread"][j]+f["N"][j]@np.cross(f["axis"][j],f["spread"][j])*thp
            add(name+"N16","分支","曲柄圆非退化"+str(j+1),"m/rad",float(abs(B[j])-1e-11),
                np.array([0,0,(1-i)*np.sign(B[j])*Bp]),margin_guard=2e-8)
        add(name+"N16","分支","双杆映射非退化","m/rad",float(f["sigma"]-1e-11),None,
            remark="冻结点正则，ρ方向算子连续；本轮未为有限预测赋数值奇异裕量导数",margin_guard=2e-8)
        add(name+"N16","实机","物理止挡、线束与热容量","未知",None,None,activity="未定",
            remark="只记录原有实机缺证，无 p 系数可声称")
        add(name+"CPE","空间","横桥与圆管","mm",float(X["space"][i]["data"]["structure"]["residual_proxy_lower_mm"]),None,
            activity="保守包络未分离",remark="原代理条件维持，实际外形与净距未识别")
    for i,name in enumerate(AXES):
        x=(X["legs"]+X["cranks"])[i] if isinstance(X["legs"],list) else np.r_[X["legs"],X["cranks"]][i]
        paired(name,"数学轴窗" if i<8 else "数值展开图","相对读角","deg",x,49. if i<8 else 180.,model["full_axis_rates_deg"][i],
               "腿轴数学原窗" if i<8 else "曲柄展开图的 ±180°，实际止挡另行取证")
    paired("d","符号分支诊断","正 d","mm",X["d"],1e6,model["relative_d_mm_rate"],"此行仅保存零点由 d>0 另列")
    rows=rows[:-2]
    add("d","符号分支","距绝对值折点","mm",float(X["d"]),model["relative_d_mm_rate"],remark="正 d 片")
    for i,w in enumerate(X["wheels"]):
        if i in ACTIVE_WHEELS:
            for key in ("法向零","滚动零","侧滑零"):
                add(w["wheel"],"接触等式",key,"m/s",0.,np.zeros(3),activity="活动等式",margin_guard=0.,
                    remark="实际轮胎带每点回代在 B 矩阵")
        else:
            h=1000*w["contact_gap_m"]
            add(w["wheel"],"单侧","各胎带保持正隙","mm",float(h),1000*model["legs"][0]["points"]["A"][2],
                remark="水平同轴，左辅轮旋转作为自由相位")
    data=[];predict=[]
    for r in rows:
        mm=r["m"]; coeff=r["coeff_X_Z_beta"]
        if coeff is not None:
            assert r["activity"]=="活动等式" or r["m_lower"]>0
        row=dict(**r)
        for label,v in dirs.items():
            if coeff is None:continue
            value=float(coeff@v)
            err=max(float(np.linalg.norm(v,1))*1e-5,1e-12)
            zero=bool(maxabs(coeff)==0)
            if zero:err=0.
            row[label+"_m_prime"]=value
            row[label+"_A_i"]=float(coeff[1:]@v[1:])
            row[label+"_B_i"]=float(coeff[0])
            row[label+"_m_prime_error"]=err
            row[label+"_trend"]="恒零" if zero else ("耗用" if value+err<0 else "恢复" if value-err>0 else "近零/未定号")
            if value+err<0:
                row[label+"_linear_scale_to_boundary"]=mm/(-value)
        data.append(row)
    for label,v in dirs.items():
        tests=[]
        for ell in (.1,):
            low=[];high=[];zero=[]
            for q in rows:
                cc=q["coeff_X_Z_beta"]
                if cc is None:continue
                c=cc[0]; AA=float(cc[1:]@v[1:]); mn=q["m_lower"]
                if q["activity"]=="活动等式":
                    assert maxabs(cc)<1e-12
                    continue
                g=(abs(v[1])+abs(v[2]))*1e-5
                if c==1.:low.append((-mn/ell-AA+g,q["point"]+" "+q["id"]))
                elif c==-1.:high.append((mn/ell+AA-g,q["point"]+" "+q["id"]))
                else:
                    assert c==0.
                    zero.append(dict(key=q["point"]+" "+q["id"],predicted_lower=mn+ell*(AA-g)))
            ll=max(low);hh=min(high)
            tests.append(dict(ell=ell,compatible_p_mm_per_unit=[ll[0],hh[0]],low_controller=ll[1],upper_controller=hh[1],
                given_p_inside=ll[0]<v[0]<hh[0],zero_column_check=zero,feasible=ll[0]<hh[0] and min(r["predicted_lower"] for r in zero)>0))
        predict.append(dict(direction=label,tangent_p="任意有限实数，所有涉及 p 的正负行在原位均严格内点",
           linear_formula="p∈[max_{B=+1}(−m/ℓ−A), min_{B=−1}(m/ℓ+A)] 且每条B=0均验m+ℓA≥0；计算保守区间时取m下界及A下界",
           unknown_constraints="实机、包络及载荷率不参与该预测",examples=tests))
    return data,predict

def study():
    rd,links,p_links,card,Q,X,R,k,spec,prof,static=preflight()
    A=q_check(card,Q,k,X,R)
    A["inputs"]=list(rd.actual.values())
    A["references"]=[str(p) for p in links];A["proposal_references"]=[str(p) for p in p_links]
    A["owner_execution_consent"]=dict(chat="我也同意",SHA256=FINGERPRINT,sign_original_untouched=True)
    A["sources_for_approvals"]="两位分析 Agent 签批记录；分析 Agent 2 的既有核验只覆盖上传原稿。"
    dump("A_原件与同点P回归.json",A)
    model=maps(X,k,spec,prof)
    cj,box=build_coefficients(X,k,model)
    KL,KR,K,CC,FF=box
    L=cj["L"];Aco=cj["A"];F=cj["f"];dK=cj["K"]
    b0=F/Aco
    z0=b0/dK
    Xv=arr(card["directions"]["X"]["v"])
    Xnorm=Xv/(Aco*Xv[2])
    zX=Xnorm[1]
    eb=-(L*zX+b0)
    rhoX=b0-dK*zX
    elow=-L*z0-b0
    zz=(zX+z0)/2
    eta=-(L*zz+b0)
    recon=A["endpoint_window"]["X_End"]
    shape=arr([eta*recon["m_B_mm"]/recon["S_mm"],zz,1./Aco])
    # Check against a second independent coefficient extraction directly
    # from heel and hip velocity rows of the full constrained map.
    Sfull=model["foot_xyz_mm_rate"][0]-np.eye(3)[0]
    assert maxabs(Sfull-model["S_rate_mm"])<1e-12
    V={"X_End基线":Xnorm,"半收差示例":shape}
    rec={c:safe_values(model["foot_xyz_mm_rate"],cj,box,v) for c,v in V.items()}
    assert rec["半收差示例"]["b_mm_bound"][0]>0 and rec["半收差示例"]["a_mm_bound"][0]>0
    assert rec["半收差示例"]["etaS_bound"][1]<rec["X_End基线"]["etaS_bound"][0]
    assert rec["半收差示例"]["rho_bound"][1]<rec["X_End基线"]["rho_bound"][0]
    sign0=FF/(CC*K); signX=iv.mpf(float(Xv[1]))/(CC*iv.mpf(float(Xv[2])))
    lower_eta=-KL*FF/(CC*K)-FF/CC
    ratio=KL/K
    assert outer(sign0)[0]>outer(signX)[1] and outer(lower_eta)[0]>0 and min(outer(ratio))>0
    qret=card["directions"]["X"]
    arch=X["from_Q"]
    dbase=dict(q_only_predicted=dict(eta_B=qret["X_per_g"],eta_L=-qret["foot_X_per_g"][0],
               eta_S=qret["X_per_g"]-qret["foot_X_per_g"][0],rho=qret["d_per_g"]),
               Q_to_X_End_average=dict(eta_B=arch["X_per_g"],eta_L=-arch["foot_margin_change_mm"][0][0]/arch["G_mm"],
               eta_S=(arch["body_X_cost_mm"]-arch["foot_margin_change_mm"][0][0])/arch["G_mm"],rho=arch["d_per_g"]),
               actual_X_End_tangent=rec["X_End基线"])
    constraints,pr=zero_limits(recon,model,X,V)
    assert all(np.min(p["examples"][0]["compatible_p_mm_per_unit"])<p["examples"][0]["compatible_p_mm_per_unit"][1] for p in pr)
    completion=dict(equations=dict(a="A*beta",b="f*beta-K*z",S_prime="kL*z+f*beta",
        normalization="beta=1/A; shape line h0=(0,1/A), n=(1,0), parameter z in mm/(unit of progression)",
        main="d>0 at X_End; all material points have identical z derivative and all programmed contacts fixed as stated",
        a_zero="beta=0: no positive g change; if z<0 then b>0 but ratios undefined; z=0 allows pure X and b=0",
        relation="eta_S=eta_min+(kL/K)*rho; eta_min=-(f/A)*(1+kL/K)",
        comparison="same frozen factors: eta_S<eta_X iff rho<rho_X iff z>z_X"),
        coeff=cj,z_open_upper=z0,z_open_upper_outward=outer(sign0),a_positive_shape_family="z∈(−∞,z0), finite p arbitrary",
        robust_set=dict(inner=f"z < {outer(sign0)[0]:.12f}",outer=f"z < {outer(sign0)[1]:.12f}",max_uncertainty_boundary="numeric z interval outside inner but inside outer is not classified from rounded coefficients; exact rho=0 excluded"),
        zero_lower_boundary_kind="open, rho=0; eta_min is infimum, no minimum",
        z_baseline=zX,z_baseline_outward=outer(signX),eta_min=elow,eta_min_outward=outer(lower_eta),
        etaX=eb,rhoX=rhoX,positive_relation_slope=outer(ratio),
        questions=[
            dict(query="g↓、d↓、ηS<ηX",status="有",exact="z_X<z<z_0，等价 0<ρ<ρ_X",
                 conservative_inner=[outer(signX)[1],outer(sign0)[0]],conservative_outer=[outer(signX)[0],outer(sign0)[1]]),
            dict(query="同时ρ≥ρ_X",status="严格改善空集",exact="ρ≥ρ_X ⇒ z≤z_X；且 ηS下调 ⇒ z>z_X。z=z_X 时两指标相等。"),
            dict(query="S′≥0且降足收差",status="空集",exact="z≥−(f/A)/kL>0，但严格降足收差要求 z<z0<0；η_S>η_min>0。")
        ],shape_witnesses=rec,baselines=dbase,translation_restore=pr,
        proof_scope="仅 X_End、固定 C1、归档水平三轮平面族的一阶允许切向，悬空 WA-L 自转相位自由且与窗口无关。",
        numerical_note="55 位有向标量以两端固定坐标不确定量传播。坐标总保护 1 nm 覆盖历史源尺寸、同支闭式和 8 mm 材料映射的浮点差；无实物公差。")
    dump("B_解析映射及紧约束.json",model)
    table("B_全窗口有符号灵敏度.csv",constraints)
    dump("C_完整形状消元与见证.json",completion)
    dump("C_X_End归档静力回读.json",static)
    rd.verify()
    dump("执行账与指纹终检.json",dict(task_sha=FINGERPRINT,used={"A":0,"B":0,"C":0},new_pose_count=0,new_probe_count=0,
         solver_count=0,boxes=0,closed_prior_unused=40,prior=12375,cumulative=12375,certificate=1,whole_machine_promotion=0,
         output_scope="停在联合审核",sources=list(rd.actual.values())))
    print(cj,rec,pr[1]["examples"][0]["compatible_p_mm_per_unit"],len(rd.actual))
    return A,model,completion,constraints,static,rd

if __name__=="__main__":
    study()

