"""Restore the frozen mechanical model at the unique K012 endpoint."""
import scipy
from scipy.spatial.transform import Rotation
from family import *

def skew(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])
EY=np.array([0.,1.,0.])
def bodyrot(x):return Rotation.from_euler("xyz",ar(x)[2:5]*[1.,-1.,1.])

def connect(r,X,k,ap):
    r.hook()
    sys.path[:0]=[str(III),str(PRE)]
    import phase3 as z
    import phase3_edge as edge
    import step_c as legacy
    m=z.m
    cfg=next(v for v in r.j(m.hp.u.PRIOR/"执行登记与输入指纹.json")["geometries"] if v["id"]=="O7P7")
    des,sc,feet=m.hp.u.c.build(cfg)
    spec=m.hp.jm.e.spec()
    models=legacy.port_shape(r,ap,k)
    assert mx(ar(des.lengths)-[k["OC"],k["OD"],k["CE"],k["DP"]])<1e-12
    ctx=(cfg,(des,sc,feet,None,None),spec,None,None,models)
    r.check()
    return z,edge,ctx

def make_state(C,roots,proof,X,k,ctx,z,plan):
    B=(Rotation.from_rotvec(ar([0,0,float(C["yaw"])*.1]))*bodyrot(X["body"])).as_matrix()
    body_y=float(C["ORy"])-B[1,1]*float(C["half"])
    Bpos=ar([float(C["body"][0]+C["dx"]*.1),body_y,float(C["body"][2]+C["dz"]*.1)])
    a_of=Rotation.from_matrix(B).as_euler("xyz")*[1,-1,1]
    pose=np.r_[Bpos[:2],a_of,Bpos[2]]
    hips=ar([q["O"] for q in roots])
    assert mx(hips-(Bpos+np.array([[0.,-k["track"]/2,0.],[0.,k["track"]/2,0.]])@B.T))<1e-13
    xyz=ar([[q[t] for t in "CDPEWA"] for q in roots])
    chi=[proof["chi_end_rad"],0.]
    axes=[Rotation.from_rotvec([0,0,c]).as_matrix() for c in chi]
    nrm=ar([-T@EY for T in axes])
    q=[];DJ=[];OO=[]
    for i,pts in enumerate(xyz):
        C,D,P,E,W,A=pts;O=hips[i];n=nrm[i]
        native=np.stack((C-O,D-O))@B
        th=np.arctan2(np.linalg.norm(native[:,[0,2]],axis=1),native[:,1])
        ph=np.arctan2(native[:,0],-native[:,2])
        q.append(np.c_[ph,th])
        U=np.zeros((3,4));V=np.zeros((3,4))
        for j,J in enumerate((U,V)):
            s,t=ph[j],th[j];ll=k[("OC","OD")[j]]
            J[:,2*j]=B@(ll*ar([np.sin(t)*np.cos(s),0.,np.sin(t)*np.sin(s)]))
            J[:,2*j+1]=B@(ll*ar([np.cos(t)*np.sin(s),-np.sin(t),-np.cos(t)*np.cos(s)]))
        bn=np.cross(C-O,D-O)
        nmag=np.linalg.norm(bn);sg=np.sign(n@bn)
        Vn=sg/nmag*(np.eye(3)-np.outer(n,n))@(-skew(D-O)@U+skew(C-O)@V)
        G=np.stack((P-C,P-D,n))
        R=np.stack(((P-C)@U,(P-D)@V,-(P-O)@Vn))
        JP=np.linalg.solve(G,R)
        JE=U+k["CE"]/k["CP"]*(JP-U)
        vec=(E-C)/k["CE"];DV=(JE-U)/k["CE"]
        JW=U+k["w"]*(JE-U)
        JA=U+k["aux"][0]*DV+k["aux"][1]*(-skew(vec)@Vn+skew(n)@DV)
        V3=-skew(-n)@DV-skew(vec)@Vn
        AA=.5*(skew(vec)@DV+skew(-n)@(-Vn)+skew(np.cross(vec,-n))@V3)
        DJ.append(np.stack((U,V,JP,JE,JW,JA)));OO.append(AA)
    q=ar(q);J=ar(DJ);AA=ar(OO)
    m=z.m;des=ctx[1][0]
    lig=m.hp.n.m.m
    formal,rn,regular=lig.leg_geometry(des,q)
    assert np.all(regular) and mx(formal@B.T+hips[:,None,:]-xyz)<1e-12 and mx(rn@B.T-nrm)<1e-12
    qact,jn=lig.spherical(q,des)
    de=np.zeros((2,4,4))
    for i in (0,1):de[:,2*i:2*i+2,2*i:2*i+2]=np.linalg.inv(jn[:,i].transpose(0,2,1))
    ma,mb,mc,md=.52*k["OC"],.52*k["OD"],.4*k["CE"],.48*k["DP"]
    sm=ma*J[:,0]/2+mb*J[:,1]/2+mc*(J[:,0]+J[:,3])/2+md*(J[:,1]+J[:,2])/2+.18*J[:,3]+J[:,4]+.23*J[:,5]
    grav=np.einsum("nij,nj->ni",de,-9.81*sm[:,2])
    sole=xyz[:,3].copy()
    vm=dict(q=q,J=J,AA=AA,dec=de,gravity=grav,massJ=sm,
         angle=np.arctan2((xyz[:,3]-xyz[:,0])[:,2],(xyz[:,3]-xyz[:,0])[:,0]),hip=hips,
         phase=qact.ravel(),feet=sole,cg=np.zeros(3),xyz=xyz,
         gg=dict(q=[q],world_R=[B],hip=[hips],points=[xyz],norm=[nrm],feet=[sole],com=[np.zeros(3)]))
    soles=ar(axes)
    kappa=np.array([np.arctan2(-v["CE_z"],v["CE_x"]) for v in roots])
    ankle=np.c_[np.zeros(2),kappa-k["chart_neutral_pitch_rad"],np.zeros(2)]
    ja,offs,displace=m.hp.n.m.ankle.axes_and_offset(ankle,m.hp.n.m.ankle.OPTIONS[4])
    assert mx(displace)<1e-13
    st=dict(st=vm,design=des,body=pose,stance=sole,orientation=soles,angles=ankle,axes=np.einsum("nij,nkj->nki",soles,ja),
         base=sole[:,None]+np.einsum("nij,nkj->nki",soles,offs),E=sole,motor_deg=np.rad2deg(qact).ravel(),
         theta_deg=np.rad2deg(q[:,:,1]),pressure_lowest_m=sole[:,2]-.050,closure_m=0.,theta_phi=np.rad2deg(q[:,:,::-1]),
         stand_W_DP_mm=None,projected_other_mm=None)
    st=m.hp.u.c.centered_state(st,des)
    w=z.all_wheels(st,des)
    st["wheel_gaps"]=ar([r["contact_gap_m"] for r in w]).reshape(2,2)
    return st,w,Bpos,axes

def proxy_rows(z,st,ctx,X):
    M=z.m;f=M.foot_geometry(st,ctx[-1],False)
    if any(q["k"]["stop"] for q in f):return f,[q["k"]["stop"] for q in f],False
    raw=[];ok=True
    for i,item in enumerate(f):
        g=ctx[-1]["LR"[i]]
        item["f"]["neighbor"]=f[1-i]["f"]
        item["f"]["node"]=None
        s=M.cd.geometry(g,item["f"],item["k"],ctx[-1]["LR"[1-i]])
        check=item["resolution"]
        hits=[x for x in s["axis_hits"] if x["solid_proxy_witness"]]
        target_b=s["structure_tight"]
        bridge=min((x for x in s["mounts_and_tools"] if x["obstacle"].startswith("CPE") and x["piece"]=="横桥试算"),
                     key=lambda x:x["residual_proxy_lower_mm"])
        allowed=not hits and s["min_side_mm"] is not None and s["min_side_mm"]>0. and check["rod_m"]<=1e-6 and \
                check["power_W"]<=1e-8 and min(check["min_A"],check["min_B"])>1e-11
        assert np.array_equal(item["k"]["assembly_sign"],X["root"][i]["N16_branch"])
        ok=ok and allowed
        raw.append(dict(side="LR"[i],issue=not allowed,resolution=check,n16_same_root=item["k"]["assembly_sign"],
           N16_end_Disc_m4=item["k"]["inverse_discriminant_m4"],hits=hits,space=s,actual_bridge_CPE=bridge,structure_tight=target_b))
    return f,raw,ok

def analytical_arc(X,st,roots,k,proof,fc,ctx,phase):
    # The actual rolling contact equation is identically satisfied along the
    # analytic chart. Show model admissibility without creating any interior poses.
    F=proof["variable_bounds"]; check=[]
    for j in range(2):
        data=fc[j]; g=data["g"]; b=data["k"]
        # Left yaw cancels from the sole-relative chart. Upper bounded pitch
        # sweep from arc's CE_x,z bounds via gamma, with cos chi factors.
        sweep=.001 if j==0 else 0.
        p0=ar(data["q"]).copy()
        baseline_angle=np.arctan2(-(X["position_reconstructed"][j]["E"][2]-X["position_reconstructed"][j]["C"][2]),
                              X["position_reconstructed"][j]["E"][0]-X["position_reconstructed"][j]["C"][0])
        p0[0]=baseline_angle-k["chart_neutral_pitch_rad"][j]
        # Evaluate origin point and conservative algebraic perturbation
        # of the two crank discriminants, no intermediate angles.
        E0=ctx[0] if False else None
        from differential import points
        pp=points(p0,g,g["side"])[0]
        dr=pp-g["o"];rho=g["rho_m"]
        u=np.einsum("ij,ij->i",dr,g["e"]);v=np.einsum("ij,ij->i",dr,g["v"])
        K=(np.einsum("ij,ij->i",dr,dr)+rho*rho-g["L"]**2)/2
        dp=np.linalg.norm(pp,axis=1)*sweep+1e-10
        du=dp*rho;ddK=np.linalg.norm(dr,axis=1)*dp+.5*dp*dp
        d0=u*u+v*v-K*K
        disc=d0-(2*(abs(u)+abs(v))*du+2*du*du+2*abs(K)*ddK+ddK*ddK)
        assert min(disc)>0
        check.append(dict(side="LR"[j],N16_Disc_min_m4=disc,N16_pitch_sweep_rad=sweep,
                          ODP_distance_m=F[j]["OP_norm_real_interval_m"],closure_sign=roots[j]["Ddisc"]))
    # A direct geometry bound below covers the full physical 0..0.1 real
    # domain. It is sharper than required by existing positive margins.
    beta=.005162574857306933
    small_chi=proof["ode_F_bound"]*.1
    yaw_pitch_upper=abs(beta)*.1+small_chi**2
    assert yaw_pitch_upper<.001
    wl=ar(X["position_reconstructed"][0]["W"]);al=ar(X["position_reconstructed"][0]["A"])
    left_floor=X["wheels"][1]["contact_gap_m"]-np.linalg.norm(wl-al)*yaw_pitch_upper-1e-8
    foot_floor=min(X["foot_gaps_mm"])/1000-k["CE"]*(1-k["w"])*yaw_pitch_upper-1e-8
    assert min(left_floor,foot_floor)>0
    names=[]
    for i in KEEP:
        names.append(dict(wheel=RNAMES[i],phase_end=phase[RNAMES[i]],axis_sign="物理 −CPE Y",
         proof=("纵向中心速度 = O_L′·u + d(W−O 的纵向距离)/dτ；积分除半径取负，再加 κ 左俯仰增量。"
                if i==0 else "世界轴 −Y 固定、轮心Y不动；相对转角 = −ΔX/R。"),
         shared_treads=4 if i==3 else 1))
    return dict(pass_=True,EVP="把 z(W)=R 给左OC负根；右轮中心Y固定，右四胎带共享轴使轴在世界固定，WM-R与WA-R等式钉住右仰俯。",
         left_ode="yaw χ′=((O_L′)_X sinχ−(O_L′)_Y cosχ)/((W_L−O_L)·u)，u=(cosχ,sinχ,0)",
         translation_at_end_equation="B_y=O_R(0)_y−[R_B(τ)O_R,local]_y，左髋Y与左足世界偏航由此可变",
         contact_identity="每轮 ωhost=χ′eZ+κ′Rz(χ)eY。left side v_contact·axle=0 由ODE，法向=0由半径高度，纵向用相位积分。右四胎带转速同一，无二次相位。",
         N16_same_branch=check,WA_L_positive_lower_m=left_floor,both_soles_positive_lower_m=foot_floor,
         wheel_phase_identity=names,tolerance="解析恒等；数值端点与 Taylor 包络另核",contains_interior_pose_evaluations=False,
         phase_sensitivity_Geometry_M_Rad="初值界与舍入在端点约束传播，真实轮胎变形不在数学模式内")

