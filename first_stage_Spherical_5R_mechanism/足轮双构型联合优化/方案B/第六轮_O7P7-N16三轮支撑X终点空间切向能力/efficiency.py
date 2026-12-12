"""Eliminate the physical X_End tangent alphabetically, not with an optimizer."""
from space import *

def shape_coeff(legs,k,old):
    ll=[]
    for u in legs:
        p=u["p"]
        vec=p["E"]-p["C"];C=p["C"]-p["O"]
        vx=ivp(p["E"][0])-ivp(p["C"][0]);vz=ivp(p["E"][2])-ivp(p["C"][2])
        cx=ivp(p["C"][0])-ivp(p["O"][0]);cz=ivp(p["C"][2])-ivp(p["O"][2])
        ll.append((C[2]/C[0],cz/cx,vec[0],vx,vec[2],vz))
    l,li,x,xi,z,zi=ll[0];r,ri,*_=ll[1]
    wh=k["w"];wi=ivp(wh)
    A=1000*(1-wh)*x;Ai=1000*(1-wi)*xi
    f=1000*(z-l*wh*x);fi=1000*(zi-li*wi*xi)
    K=r-l;Ki=ri-li;M=r+l;Mi=ri+li
    c1i=li/Ki;c0i=-(fi/Ai)*(1+c1i)
    assert outs(Ai)[0]>0 and outs(Ki)[0]>0 and outs(fi)[1]<0 and outs(Mi)[0]>0
    # Use independent envelope of recovered and frozen coefficient intervals.
    def hull(x,exp):
        a0=outs(x)
        return iv.mpf([min(a0[0],exp[0]),max(a0[1],exp[1])])
    c0i=hull(c0i,old["eta_min_outward"]);c1i=hull(c1i,old["positive_relation_slope"])
    return dict(A=A,f=f,kL=l,kR=r,K=K,M=M,c0=-(f/A)*(1+l/K),c1=l/K),dict(A=Ai,f=fi,kL=li,kR=ri,K=Ki,M=Mi,c0=c0i,c1=c1i)

def candidate_set(H,B,A,legs,X,k,prevC,stock):
    coeff,guard=shape_coeff(legs,k,prevC)
    K, M, f, z1=[coeff[q] for q in ("K","M","f","A")]
    px=1/z1
    fpx=f*px
    rX=prevC["rhoX"]
    exact_k=coeff["kL"]
    d=prevC["shape_witnesses"]["X_End基线"]["input"]
    defs={}
    defs["X_End基线"]=dict(y=np.r_[d,0.,0.,0.,0.],relation="历史冻结平面，不存在相对其自身线的严格突破")
    # v=(p,z,beta,wx,wy,wz,free rotor) in [mm,mm,rad,rad,rad,rad,rad].
    for title,rho,z,class_ in (("等收差且净恢复",rX,1.,"exact same archived rho, positive S restore"),
                       ("高收差且净恢复",rX+.1,1.,"strict robust excess of rho over archived baseline"),
                       ("等收差零消耗",rX,-(rX+fpx)/M,"exact symbolic Sprime=0")):
        hX=(rho-fpx+K*z)/2
        sg=hX+exact_k*z+fpx
        p=-sg/2 if title!="等收差零消耗" else 0.
        v=np.array([p,z,px,0.,0.,hX/125,0.])
        defs[title]=dict(y=v,relation=class_,rho_algebra="omega_z=(rho−f/A+Kz)/(250), omega_x=0",S_algebra="Sprime=(rho+f/A+(kL+kR)z)/2")
    made={}
    rho_bound=prevC["shape_witnesses"]["X_End基线"]["rho_bound"]
    eta_bound=prevC["shape_witnesses"]["X_End基线"]["etaS_bound"]
    for title,d0 in defs.items():
        y=a(d0["y"]);p,z,beta,wr,wp,wy,_=y
        x=B@y
        base_row=a(A["objective_rows_g_d_S_mm"])@y
        aan,bbn,sn=-base_row[0],-base_row[1],base_row[2]
        a_i=guard["A"]*iv.mpf(float(beta))
        b_i=2*iv.mpf(125.*float(wy))-guard["K"]*iv.mpf(float(z))-guard["M"]*iv.mpf(125.*float(wr))+guard["f"]*iv.mpf(float(beta))
        s_i=iv.mpf(125.*float(wy))+guard["kL"]*iv.mpf(float(z)-125.*float(wr))+guard["f"]*iv.mpf(float(beta))
        e_i=-s_i-guard["c0"]*a_i-guard["c1"]*b_i
        rx=b_i-iv.mpf(rho_bound)*a_i
        ex=-s_i-iv.mpf(eta_bound)*a_i
        assert outs(a_i)[0]>0 and outs(b_i)[0]>0
        if title!="X_End基线":
            assert outs(e_i)[1]<0 and outs(ex)[1]<0
        if title in ("等收差且净恢复","高收差且净恢复"):
            assert outs(s_i)[0]>0
        if title=="高收差且净恢复":
            assert outs(rx)[0]>0
        mats=[]
        for leg in legs:
            vv=np.array([q@x for q in leg["material_vel"]])*1000.
            hi=np.max(vv[:,2]);lo=np.min(vv[:,2])
            assert abs(hi-lo)<1e-10
            rate=leg["sole"]@x*1000.
            mats.append(dict(side=leg["side"],vertex_velocity_mm=vv,material_world_m=leg["material_m"],
                 controlling_low=list(range(8)),controlling_high=list(range(8)),minimum_height_rate_mm=lo,
                 maximum_height_rate_mm=hi,ref_origin_rate_world_mm=rate,
                 height_rate_bounds_mm=outs(-a_i) if leg["side"]=="L" else [0.,0.],
                 roll_pitch_world_rad=[0.,0.],yaw_world_rad=leg["sole_yaw"]@x,
                 condition="整面一阶下降" if leg["side"]=="L" else "整面一阶高度恒定"))
        assert abs(mats[0]["minimum_height_rate_mm"]+aan)<1e-10 and abs(aan-1)<1e-10
        mB=-x[0]*1000
        mL=legs[0]["sole"][0]@x*1000
        mR=-(legs[1]["sole"][0]@x)*1000
        assert abs(mB+mL-sn)<1e-10
        outputs=np.r_[np.vstack([leg["upper_rates_rad"] for leg in legs])@x,np.vstack([leg["N16_rates_rad"] for leg in legs])@x]
        r=[dict(mode=mode["id"],eq_residual=mx((mode["equivalent_J"]@x)/mode["row_scale"]),
                unilateral_min=float(np.min(mode["G"]@x))) for mode in H]
        assert max(u["eq_residual"] for u in r)<1e-8 and min(u["unilateral_min"] for u in r)>-1e-10
        made[title]=dict(**d0,physical_24=x,rotate_world_body_rate=x[3:6],first_12_output_rate_deg=outputs/DEG,
             a_before_renorm=aan,a_positive_bound=outs(a_i),normalize_scale=1.,b=bbn,b_bound=outs(b_i),
             rho=bbn/aan,rho_bounds=outs(b_i/a_i),etaS=-sn/aan,etaS_bound=outs(-s_i/a_i),E_same_rho=outs(e_i),
             X_rho_excess=outs(rx),E_X_absolute=outs(ex),S_derivative=sn,S_derivative_bound=outs(s_i),
             exact_zero_via="z=−(rho+f/A)/(kL+kR) ⇒ S′=0" if title=="等收差零消耗" else None,
             exact_equal_rho_via="按同一名义源系数反代 250·ωz=rho−f/A+Kz；独立数值舍入区间包含等号" if title.startswith("等收差") else None,
             eta_B=-mB/aan,eta_L=-mL/aan,absolute_window_signed_derivative=[mB,mL,mR],sum_check=abs(mB+mL-sn),
             wheel_relative_phase_rate=[x[20],None,x[22],x[23]],foot_face=mats,physical_mode_checks=r)
    # General functional equation; the X-plane forms a unique comparison
    # representative at every finite rho>0, with right modes unchanged.
    return made,dict(coeff=coeff,guard={q:outs(x) for q,x in guard.items()},
      complete_space_eq=["a=A β","b=f β−K z−125(kL+kR) ωx+250 ωz",
        "S′=kL z+f β−125 kL ωx+125 ωz",
        "E=−S′−c₀a−c₁b =125[(kL+c₁(kL+kR))ωx−(1+2c₁)ωz]"],
      matching_plane="任意有限 rho>0，令 α=1/A、z=(f/A−rho)/K、机身角率=0；全部窗口严格内点，原水平三轮平面分支可比。",
      in_plane_limits_still_apply=["E=0","rho≥rhoX ⇒ etaS≥etaX","rho>0 ⇒ S′<0"],
      fixed_physical_scope="水平板、原三轮，正载点不变。本轮允许的全部三个 WA-R 零点保持/可离选择均归约同一核。",
      material_slice="左右全材料面水平，8个顶点并列；速度对材料坐标为仿射，且竖向部分恒等。没有倾斜/边缘收益片。",
      diagnostics="没有显式给世界速度上限。本报告只认定给定有限方向及完整平面/空间模型结构，不从归一化系数推实机速度能力。")

def windows_for(T,X,facts,prior_B,legs,examples):
    rv=(orient(X["body"])*orient(prior_B["ref_body"]).inv()).as_rotvec()
    U=skew(rv);norm=np.linalg.norm(rv)
    c=1/12+norm*norm/720 if norm<1e-3 else (1-.5*norm/np.tan(.5*norm))/norm**2
    phi=(np.eye(3)-.5*U+c*U@U)/DEG
    limits=[]
    def row(side,key,margin,coef,unit,scope=None):
        v=coef if coef is None else a(coef)
        err=2e-6 if unit in ("mm","deg") else 1e-7
        present=float(margin) if margin is not None else None
        assert present is None or present>err
        limits.append(dict(part=side,window=key,margin=present,unit=unit,margin_lower=None if present is None else present-err,
                           rates_24=v,status="严格内点" if present is not None else "未定量",scope=scope))
    def pair(side,key,e,bound,mu,coef,scope=None):
        row(side,key+"+",bound-e,-coef,mu,scope);row(side,key+"-",bound+e,coef,mu,scope)
    eye=np.eye(24)
    for i,j in enumerate("XYZ"):
        pair("机身",j,facts["body_offset_mm"][i],20.,"mm",1000*eye[i])
        pair("机身","旋转对数"+j,rv[i]/DEG,3.,"deg",phi[i]@eye[3:6],
             "固定 reference；用世界左雅可比逆，机身 Z 世界角率不是一般 Euler yaw 率")
    for i,leg in enumerate(legs):
        for j,x in enumerate("XYZ"):
            pair(leg["side"]+"足",x,facts["sole_offset_mm"][i,j],20.,"mm",1000*leg["sole"][j])
        n=14+3*i
        for j,key in enumerate(("Roll","Pitch","相对 Yaw")):
            coef=(eye[n]/DEG if j==0 else eye[n+1]/DEG if j==1 else np.zeros(24))
            pair(leg["side"]+"踝",key,math_val(leg["N16"]["pitch"]/DEG,j),[30.,110.,.05][j],"deg",coef,
                 "相对 Yaw 机械锁定，余量列仅复核历史数值窗")
        for j in (0,1):
            pair(leg["side"]+"G"+str(j+1),"极角相对90度",0.,10.,"deg",eye[7+4*i+2*j]/DEG)
        for j,x in enumerate(("C","D","P")):
            row(leg["side"]+"腿",x+"至地面代理",1000*leg["p"][x][2]-6.95,1000*leg["points"][x][2],"mm")
        row(leg["side"]+"足","最低有效下表面",X["foot_gaps_mm"][i],1000*leg["sole"][2],"mm")

    c=np.vstack([l["upper_rates_rad"] for l in legs]+[l["N16_rates_rad"] for l in legs])/DEG
    for i,axis in enumerate(NAMES):
        pair(axis,"轴读角", (X["legs"]+X["cranks"])[i],49. if i<8 else 180.,"deg",c[i],
             "N16 的±180仅软件展开图，实体止挡待证" if i>=8 else "相对归档零位")
    for j,point in enumerate(X["wheels"][1]["contact_xyz_m"]):
        arm=a(point)-X["wheels"][1]["center"]
        vz=legs[0]["points"]["A"][2]+np.cross(legs[0]["CPE_omega"].T,arm).T[2]
        row("WA-L","胎带点"+str(j)+"正隙",1000*point[2],1000*vz,"mm","原轴水平，转子相位此处不影响Z速度")
    row("两足","有符号相对纵向差的正片",facts["d"],1000*(legs[1]["sole"][0]-legs[0]["sole"][0]),"mm","距绝对值折点")
    for i,j in enumerate(("L","R")):
        row(j+"N16","传动奇异、支链碰撞与真实止挡",None,None,"未知","当前同支正则，保留横桥/CPE未分离与机械边界待证")
    rows=[]
    for it in limits:
        row0=it.copy()
        for name,m in examples.items():
            if it["rates_24"] is not None:
                d=float(it["rates_24"]@m["physical_24"])
                row0[name+"_mprime"]=d
                row0[name+"_rate_scope"]="系数归档几何误差；速度只用于线性预测"
                row0[name+"_linear_at_mprime_negative"]=it["margin"]/(-d) if d<-1e-8 else None
        rows.append(row0)
    return rows
def math_val(v,j):return v if j==1 else 0.

