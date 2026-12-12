"""Execute A, then only the passed named B domains, then independent C."""
from run import *
from efficiency import *

def independently(X,k,modes,legs,probes,coeff,old):
    checks=[]
    for name,d in probes.items():
        x=a(d["physical_24"]);y=a(d["y"])
        vv=[leg["points"] for leg in legs]
        details=[]
        for i,L in enumerate(legs):
            p=L["p"];O,C,D,P,E,W,A=(p[t] for t in ("O","C","D","P","E","W","A"))
            V={kk:JJ@x for kk,JJ in vv[i].items()}
            length=[]
            for a0,b0 in (("O","C"),("O","D"),("C","P"),("D","P"),("C","E")):
                q=p[b0]-p[a0]
                length.append(q@(V[b0]-V[a0])/np.linalg.norm(q))
            omega=L["CPE_omega"]@x
            offdot=V["E"]-V["C"]-np.cross(omega,E-C)
            shell=[]
            for j,wh in enumerate(("W","A")):
                wid=2*i+j
                if wid not in KEEP:continue
                card=X["wheels"][wid];axis=a(card["axis"]);center=p[wh]
                idx=[a(q) for q in card["contact_xyz_m"]]
                if j==0:idx.extend(center-card["radius"]*UP+u*axis for u in (-.014,.014))
                for P0 in idx:
                    pvel=V[wh]+np.cross(omega+x[20+wid]*axis,P0-center)
                    shell.append(dict(wheel=card["wheel"],point=P0,xyz_velocity_m=pvel))
            td=L["N16_rates_rad"]@x
            fr=L["N16"]
            repeat=fr["B"]*td/fr["axis_sign"]-fr["A"]@a([x[15+3*i],(1-2*i)*x[14+3*i]])
            assert mx(length)<1e-10 and mx(offdot)<1e-10 and mx(repeat)<1e-10
            assert max(mx(s["xyz_velocity_m"]) for s in shell)<1e-10
            # Material world point relative to the real sole origin.  Choose
            # the lowest and highest independently of the model's target rows.
            vs=L["sole"]@x
            sole_yaw=x[16+3*i]
            face=a([vs+np.cross([0.,0.,sole_yaw],q-E) for q in L["material_m"]])
            details.append(dict(side=L["side"],length_residual=length,CPE_motion_residual=offdot,
                    actual_contact_vel=shell,N16_scalar_residual=repeat,calc_sole_v=vs,
                    surface_min=np.min(face[:,2])*1000,surface_max=np.max(face[:,2])*1000))
        fl,fr=details
        g=-fl["surface_min"]; b=1000*(fl["calc_sole_v"][0]-fr["calc_sole_v"][0])
        S=1000*(fl["calc_sole_v"][0]-x[0])
        c0,c1=coeff["c0"],coeff["c1"]
        expression=-S-c0*g-c1*b
        # E reconstructed independently from only the physical body roll/yaw:
        kk=coeff["kL"];M=coeff["M"]
        independent_row=125*(kk+c1*M)*x[3]-125*(1+2*c1)*x[5]
        assert abs(expression-independent_row)<1e-10
        assert mx(a([g,b,S])-[d["a_before_renorm"],d["b"],d["S_derivative"]])<1e-10
        assert d["E_same_rho"][0]<=expression<=d["E_same_rho"][1]
        checks.append(dict(direction=name,part_checks=details,g=g,b=b,S=S,E_by_world_velocity=expression,
            E_by_roll_yaw_algebra=independent_row,E_interval=d["E_same_rho"],S_sum_difference=abs(sum(d["absolute_window_signed_derivative"][:2])-S)))
    return checks

def euler_checks(X,examples):
    # World angular velocity = [Rz Ry ex, Rz ey, ez]*[rx', ry', rz'].
    p=a(X["body"]);ry=Rotation.from_euler("y",-p[3]);rz=Rotation.from_euler("z",p[4])
    E=np.column_stack(((rz*ry).apply(EX),-rz.apply(EY),UP))
    assert abs(np.linalg.det(E))>.99
    return [dict(name=k,world_body_omega=v["rotate_world_body_rate"],
                 original_body_euler_rates=np.linalg.solve(E,v["rotate_world_body_rate"]),
                 note="归档输出顺序 roll、负 world-Y pitch、yaw；非窗口旋转对数")
            for k,v in examples.items()]

def study():
    rd,X,base,k,spec,geo,oldB,oldC,oldA,static,up=preflight()
    L,ank,contacts,rims=assembly(X,k,spec,geo,static)
    B,oracles=parametric(X,k,L)
    M,cam=branches(X,L,ank,contacts,rims,B)
    tab("A_空间约束来源和轮带索引.csv",source_rows(X,k,up,contacts,rims))
    start=Qread(oldA,oldC,X)
    Gate=a_gate(L,B,oracles,M,X,k,oldB,oldC)
    Gate["point"]=X["key"];Gate["s"]=17/1024
    Gate["base_windows"]=start
    Gate["model"]=L
    Gate["contact_map"]=contacts;Gate["main_rim_nonpenetration"]=rims
    Gate["named_branches"]=M
    Gate["geometry_uncertainty"]=dict(reference="上轮 C 的闭式原坐标保护量 1 nm；旧上界小于 2.429e−11 m",
        scope="用1 nm 对原半径、轴点或刚体几何量的数字回读留保护；无实体制造含义",
        SVD="按原列缩放和原行单位打印；17/20 的下界另有非零物理解算主元和独立显式核，数值阈值仅验证")
    out("A_空间矩阵秩与平面回归.json",Gate)
    print("A",Gate["pass_"],Gate["scaled_plane_map_largest_diff"],[(x["id"],x["rank"]["ranks_at_thresholds"]) for x in M],flush=True)
    assert Gate["pass_"]
    E,c=candidate_set(M,B,Gate,L,X,k,oldC,start)
    c["Euler_versus_world"]=euler_checks(X,E)
    W=windows_for(B,X,start,oldA["endpoint_window"]["X_End"],L,E)
    tab("B_逐窗有符号代价.csv",W)
    source_load=[]
    for s in static:
        source_load.append(dict(source=s["solver"]["key"],method=s["solver"]["backend"],source_call=s["solver"]["number"],
          lower_N=s["retained_normal_lower_N"],min_leg_Nm=s["min_leg_Nm"],min_N16_Nm=s["min_crank_Nm"],
          note="仅 X_End 同点原静力，新增方向无配载"))
    tests=[]
    for m in M:
        for lab in ("①等收差严格突破","②ρ≥ρX且两指标改善","③严格降足收差时S′≥0"):
            witness={"①等收差严格突破":"等收差且净恢复","②ρ≥ρX且两指标改善":"高收差且净恢复","③严格降足收差时S′≥0":"等收差且净恢复"}[lab]
            d=E[witness]
            tests.append(dict(branch=m["id"],zero_points_held=m["zero_WA_R_points_held_list"],zero_constraints="可释放点全相切；严格离开子片无一阶见证",
                sole_stratum="平面水平，左右各8材面顶点均等高同速",claim=lab,status="有同点方向",witness=witness,
                a_bound=d["a_positive_bound"],b_bound=d["b_bound"],rho_X_excess=d["X_rho_excess"],
                E_same_rho_bound=d["E_same_rho"],E_X_absolute_bound=d["E_X_absolute"],S_prime_bound=d["S_derivative_bound"]))
    tests.extend([dict(branch="水平原平面施回",claim=lab,status="完整该平面集合已证限制",witness=None)
                  for lab in ("①E严格小于零","②ρ≥ρX且η低于X","③S′不减")])
    tests.extend([dict(branch=br,claim="未比较",status="比较域外",witness=None) for br in
                  ("允许足板倾斜","正载轮释放/新增支点","四轮或足底接载")])
    tab("B_三命题分片验收.csv",tests)
    C=independently(X,k,M,L,E,c["coeff"],oldC)
    out("B_空间方向与效率证据.json",dict(point="X_End",comparisons=E,proof=c,source_load=source_load))
    out("C_原方程独立复核.json",dict(kinematic_rows=C,relation_error_bound="系数取重建与原平面界并包",source_load=source_load,
         equalities=dict(zero_S="等收差零消耗由同一系数的消元式为严格零，固定显示数值的误差带跨零",baseline_rho="相等候选由归档基线同ρ反代，高收差见证正余量不靠等号边界")))
    rd.verify()
    out("执行账与指纹终检.json",dict(task=SHA,A_calls=0,B_calls=0,C_calls=0,new_poses=0,hard_stops="三方联合审核",new_test_poses=0,
         finite_steps=0,difference_probes=0,explicit_geometries=0,optimizations=0,load_allocations=0,strict_interval_boxes=0,
         prior=12375,cumulative=12375,certificate=1,whole_machine_promotion=0,source_files=list(rd.actual.values())))
    print("B",[(name,v["rho"],v["etaS"],v["E_same_rho"],v["S_derivative_bound"]) for name,v in E.items()],flush=True)

if __name__=="__main__":
    study()

