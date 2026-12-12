"""Signed space proxies and static LP at the one analytic endpoint."""
from step_b import *
import time
from datetime import datetime, timezone, timedelta

def port_shape(r,appendix,cal):
    fit=r.j(appendix[24])["maps"]
    raw=r.csv(appendix[25])
    wheel_cards={v["wheel"]:v for v in r.j(III/"A_四轮物理卡.json")}
    models={}
    geo=r.j(appendix[33])["features"]
    stock_path=Path(next(p for p in r.j(appendix[34])["inputs"] if p.endswith("AA2_研究外形定义.json")))
    stock=r.j(stock_path)["stock_mm"]
    for row in raw:
        if row["seed"]!="N16":continue
        s=row["side"];a=fit[s];sg=1-2*int(s=="R")
        arr=lambda key:vec(json.loads(row[key]))
        g={k:vec(a[k]) for k in ("u","aw","nw","oC","R_native_to_comp")}
        poly=next(f for f in geo if f["properties"].get("profile")=="HPT_slot32" and f["properties"]["physical_leg"]==s)
        g.update(side=s,seed="N16",rail=[(tag,vec(p),vec(ax),lo,hi,r0,ri) for tag,p,ax,lo,hi,r0,ri in a["rail"]],
                 neutral_joints={k:yrot(cal["chart_neutral_pitch_rad"][int(s=="R")]).apply(wheel_cards[f"{tag}-{s}"]["host_center_m"])
                                for k,tag in (("W","WM"),("A","WA"))},
                 a=arr("crank_axes_math"),o=arr("drive_station_midpoints_m"),
                 physical_outward=arr("physical_drive_axis"),axis_sign=arr("theta_to_physical_sign"),
                 F=arr("fixed_F_comp_m"),branch=arr("E0_branch"),L=arr("L_eye_mm")*.001,rho_m=.024,
                 e=arr("output_crank_eye_E0_m")-arr("drive_station_midpoints_m"),stock=stock,width_mm=120.,h_mm=24.,
                 sole_points=np.array([[0.,sg*.030,-.030],[0.,-sg*.030,-.030]]),
                 board_poly_m=vec(poly["geometry"]["coordinates"][0][:-1])*.001)
        p0=arr("plate_eyes_comp_m")
        g["e0_q"]=np.array([np.arctan2(p0[0,0],-p0[0,2]),0.])
        assert mx(yrot(-g["e0_q"][0]).apply(g["sole_points"])-p0)<1e-12
        g["center"]=g["o"].mean(axis=0);g["v"]=np.cross(g["a"],g["e"])
        models[s]=g
    return models

def skew(v):
    x,y,z=v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def assembled(stations,angles,cal,pose,des,M):
    """Replace historical finite-difference operators with exact point derivatives."""
    origin=vec(pose)[[0,1,5]]
    B=rotation_of(pose).as_matrix()
    pts=xyzh(stations)
    hips=np.array([r["O"] for r in stations])
    q=[];AA=[];DJ=[];norm=[];sig=[]
    for i,v in enumerate(pts):
        C,D,P,E,W,A=v
        O=hips[i]
        n=np.cross(C-O,D-O)
        mag=np.linalg.norm(n)
        sn=-np.sign(n[1])
        n*=sn/mag
        norm.append(n)
        # Only two rays of leg-local phi and theta are independent. Global
        # position and base orientation stay fixed for the leg load map.
        ray=np.array([C-O,D-O])@B
        q.append(np.c_[np.arctan2(ray[:,0],-ray[:,2]),[np.pi/2,np.pi/2]])
        first=np.zeros((3,4));second=first.copy()
        for j,(dest,center) in enumerate(((first,C),(second,D))):
            dest[:,2*j]=-np.cross(B[:,1],center-O)
            dest[:,2*j+1]=-B[:,1]*cal[("OC","OD")[j]]
        Vn=sn/mag*(np.eye(3)-np.outer(n,n))@(-skew(D-O)@first+skew(C-O)@second)
        K=np.stack((P-C,P-D,n))
        Vp=np.linalg.inv(K)@np.stack(((P-C)@first,(P-D)@second,-(P-O)@Vn))
        Ve=first+cal["CE"]/cal["CP"]*(Vp-first)
        Vu=(Ve-first)/cal["CE"];u=(E-C)/cal["CE"]
        Vw=first+cal["w"]*(Ve-first)
        Va=first+cal["aux"][0]*Vu+cal["aux"][1]*(-skew(u)@Vn+skew(n)@Vu)
        A3=np.cross(u,-n)
        V3=-skew(-n)@Vu-skew(u)@Vn
        om=.5*(skew(u)@Vu+skew(-n)@(-Vn)+skew(A3)@V3)
        DJ.append(np.stack((first,second,Vp,Ve,Vw,Va)));AA.append(om)
    J=np.array(DJ);AA=np.array(AA);q=np.array(q);norm=np.array(norm)
    motor,upper=M.hp.n.m.m.spherical(q,des)
    de=np.zeros((2,4,4))
    for z in (0,1):
        de[:,2*z:2*z+2,2*z:2*z+2]=np.linalg.inv(upper[:,z].transpose(0,2,1))
    ma=.52*cal["OC"];mb=.52*cal["OD"];mc=.4*cal["CE"];md=.48*cal["DP"]
    massJ=ma*J[:,0]/2+mb*J[:,1]/2+mc*(J[:,0]+J[:,3])/2+md*(J[:,1]+J[:,2])/2+.18*J[:,3]+J[:,4]+.23*J[:,5]
    gravity=np.einsum("nij,nj->ni",de,-9.81*massJ[:,2])
    sole=pts[:,3].copy()
    sb=dict(g={"dummy":0},q=q,J=J,AA=AA,dec=de,gravity=gravity,massJ=massJ,
        angle=np.arctan2((pts[:,3]-pts[:,0])[:,2],(pts[:,3]-pts[:,0])[:,0]),hip=hips,
        phase=motor.flatten(),feet=sole,cg=np.zeros(3),xyz=pts,
        gg=dict(q=[q],world_R=[B],hip=[hips],points=[pts],norm=[norm],feet=[sole],com=[np.zeros(3)]))
    ank=np.column_stack((np.zeros(2),angles-cal["chart_neutral_pitch_rad"],np.zeros(2)))
    aa,off,shift=M.hp.n.m.ankle.axes_and_offset(ank,M.hp.n.m.ankle.OPTIONS[4])
    assert mx(shift)<1e-12
    orient=np.tile(np.eye(3),(2,1,1))
    st=dict(st=sb,design=des,body=pose,stance=sole,orientation=orient,angles=ank,axes=aa,base=sole[:,None]+off,
        E=pts[:,3],motor_deg=np.rad2deg(motor).ravel(),theta_deg=np.rad2deg(q[:,:,1]),
        pressure_lowest_m=sole[:,2]-.050,closure_m=0.,
        theta_phi=np.rad2deg(q[:,:,::-1]),stand_W_DP_mm=None,projected_other_mm=None)
    return M.hp.u.c.centered_state(st,des)

def n16_branch_guard(M,g,fc,start):
    lower=[]
    for i,s in enumerate("LR"):
        p0=M.df.points(vec([start["geom"]["st_ankle_deg"][i][1]*DEG,0.]),g[s],s)[0]
        d0=p0-g[s]["o"]
        v=g[s]["v"];rho=g[s]["rho_m"];L=g[s]["L"]
        U=np.einsum("ij,ij->i",d0,g[s]["e"])
        V=np.einsum("ij,ij->i",d0,v)
        K=(np.einsum("ij,ij->i",d0,d0)+rho**2-L**2)/2
        disc=U**2+V**2-K**2
        # A plate eye rotates by at most the given commanded left pitch.
        dd=np.linalg.norm(p0,axis=1)*(.04*.02194964615472573 if i==0 else 0.)
        du=dd*rho
        dk=np.linalg.norm(d0,axis=1)*dd+.5*dd*dd
        error=2*(abs(U)+abs(V))*du+2*du*du+2*abs(K)*dk+dk*dk
        lower.append(dict(side=s,disc_at_start_m4=disc,disc_whole_segment_lower_m4=disc-error,
                          branch=fc[i]["k"]["assembly_sign"],endpoint_crank_deg=fc[i]["angle_deg"]))
    assert all(min(x["disc_whole_segment_lower_m4"])>0 for x in lower)
    return lower

def stat(M,z,edge,mod,ctx,st,fc,target,Cal):
    from scipy.optimize import linprog
    from scipy import sparse
    assert target["pass_"]
    # The historical "local_CPE" mode uses exactly zero remote-law
    # Jacobian contribution. Avoid evaluating the unrelated 1090-frame
    # reference path by supplying the unused values only in this lexical call.
    original=M.hp.n.m.foot.reference
    def direct_local(chart,laws):
        assert laws is None
        return np.zeros(2),np.zeros((2,4))
    try:
        M.hp.n.m.foot.reference=direct_local
        p=M.prepare(st,ctx,fc,("W","WA"))
    finally:
        M.hp.n.m.foot.reference=original
    assert p["mode"]==("W","WA")
    U=p["ub"];u=p["u"]; A=p["eq"];b=p["b"];n=len(p["obj"])
    per=np.zeros((4,n))
    box=list(p["bounds"])
    for k,(side,role,band,point,_) in enumerate(p["system"]["points"]):
        wheel=side*2+role-1
        assert role in (1,2) and abs(point[2])<1e-7 and wheel in KEEP
        box[3*k:3*k+3]=[(0.,0.),(0.,0.),(0.,z.TOTAL)]
        per[wheel,3*k+2]=1.
    U=sparse.vstack((sparse.hstack((U,sparse.csr_matrix((U.shape[0],1)))),sparse.csr_matrix(np.c_[-per[list(KEEP)],np.ones(3)])),format="csr")
    u=np.r_[u,np.zeros(3)]; A=np.c_[A,np.zeros(len(A))]
    box=box+[(0.,z.TOTAL)];c=np.r_[np.zeros(n),-1.]
    results=[]; calls=[]; ports=[];torque=[]
    callpath=OUT/"C_调用.jsonl"
    collected={a["id"]:a for a in [json.loads(v) for v in callpath.read_text(encoding="utf8").splitlines()]} if callpath.exists() else {}
    returnpath=OUT/"C_返回.jsonl"
    stored={a["id"]:a for a in [json.loads(v) for v in returnpath.read_text(encoding="utf8").splitlines()]} if returnpath.exists() else {}
    assert set(stored)==set(collected), "Unterminated original ledger entry requires review."
    def log(file,row):
        with (OUT/file).open("a",encoding="utf8") as out:
            out.write(json.dumps(row,ensure_ascii=False,default=val)+"\n");out.flush();os.fsync(out.fileno())
    input_fields=dict(A=A,b=b,U=U.toarray(),u=u,lower=vec(box)[:,0],upper=vec(box)[:,1],c=c,
                      gravity=p["gravity1"],axis_map=p["matrix"])
    envelope=OUT/"C_同点力学矩阵.npz"
    if envelope.is_file():
        with np.load(envelope) as prior:
            assert all(np.array_equal(prior[k],a,equal_nan=True) for k,a in input_fields.items()), "Frozen C matrix changed"
    else:
        np.savez_compressed(envelope,**input_fields)
    for i,method in enumerate(("highs-ipm","highs-ds"),1):
        if i in stored:
            from types import SimpleNamespace
            rec=stored[i]
            assert rec["method"]==method and rec["parent_key"]==KEY and rec["iteration_limit"]==500
            snapshot=np.load(OUT/rec["raw_vector"])["x"] if rec["raw_vector"] else None
            res=SimpleNamespace(success=rec["status"]==0,x=snapshot,message=rec["message"])
            calls.append(rec)
        else:
            call=dict(id=i,parent_key=KEY,point_id=KEY,method=method,iteration_limit=500,package="C",
                branch="主配载" if i==1 else "独立复核",timestamp=datetime.now(timezone(timedelta(hours=8))).isoformat())
            log("C_调用.jsonl",call)
            res=None;now=time.perf_counter()
            try:
                res=linprog(c,A_eq=A,b_eq=b,A_ub=U,b_ub=u,bounds=box,method=method,
                         options=dict(maxiter=500,time_limit=25.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
            finally:
                key=f"C_{i:02d}_原始解.npz" if res is not None and res.x is not None else None
                if key:
                    np.savez_compressed(OUT/key,x=res.x)
                rec=dict(**call,raw_vector=key,status=None if res is None else int(res.status),
                    message=None if res is None else res.message,iterations=None if res is None else int(res.nit),elapsed_s=time.perf_counter()-now)
                log("C_返回.jsonl",rec);calls.append(rec)
        if not res.success:
            results.append(dict(call=i,pass_=False,reason=res.message))
            continue
        met=edge.verify_solution(ctx,p,res.x[:n])
        check=met["metrics"]["checks"]; cap=met["metrics"]["limits"]
        grid=np.asarray(met["metrics"]["slot_contact_force"])
        raw_error=mx(A@res.x-b); ub_error=max(float(np.max(U@res.x-u,initial=0.)),0.)
        ww=met["all_wheels"];lower=[];force_mass=[]
        for k in KEEP:
            w=ww[k]
            fz=vec(w["forces_N"])[:,2];fzsum=sum(fz)
            force_mass.append(fz@vec(w["force_points_m"])/fzsum)
        x=np.vstack((np.ones((1,3)),np.array(force_mass)[:,:2].T/.10))
        sl=np.linalg.svd(x,compute_uv=False)[-1]
        guard=np.sqrt(3)*(1e-5+2*1e-6/.1+4*z.TOTAL*1e-7/.1)/sl
        forces=np.array([a["resultant_N"] for a in ww])
        assert mx(forces[:,:2])==0 and mx(forces[1])==0 and grid.shape==(1440,3) and mx(grid)==0
        keep_forces=np.vstack([vec(ww[k]["forces_N"]) for k in KEEP])
        assert mx(keep_forces.ravel()-res.x[:-2])<1e-12
        lower=forces[list(KEEP),2]-guard
        all_t=np.array(met["metrics"]["torque"]); all_a=np.r_[met["angle_deg"],met["curve_deg"]]
        margin=np.r_[[11.16]*8,[10.]*4]-abs(all_t)
        assert mx(margin-met["joint_margin"])<1e-8
        good=bool(met["pass_"] and min(lower)>0 and min(margin)>=0 and raw_error<1e-5 and ub_error<1e-7
                  and all(v<=cap[k] for k,v in check.items()) and met["independent_joint_error"]<=1e-6
                  and all(mx(w["axis_torque_Nm"])<1e-6 for w in ww))
        for sa,x0 in zip("LR",met["corrected_interfaces"]):
            R=vec(x0["R_comp_to_world"]); E=vec(x0["E_world_m"])
            for lab,xw,a,act in (("O1",x0["O_comp_m"][0],x0["O_on_support"][0],"曲柄及长杆对输出轴端支承"),
                ("O2",x0["O_comp_m"][1],x0["O_on_support"][1],"曲柄及长杆对输出轴端支承"),
                ("F",x0["F_comp_m"],x0["F_on_CPE"],"驱动安装及支承对CPE"),("E",np.zeros(3),x0["E_on_CPE"],"中间架对CPE")):
                f,mm=vec(a).reshape((2,3))
                ports.append(dict(call=i,side=sa,point=lab,action=act,coordinate="world",reference_point_m=E+R@xw,
                        force_N=R@f,moment_Nm=R@mm))
        for name,t,a,m in zip(z.NAMES,all_t,all_a,margin):torque.append(dict(call=i,axis=name,angle_deg=a,tau_Nm=t,margin_Nm=m))
        results.append(dict(call=i,pass_=good,physical_force_N=forces,lower_N=lower,guard_N=guard,
            solver_residual_max=raw_error,inequality_excess=ub_error,force_grid_encoding={"shape":[2,720,3],"all":0.0},
            force_free_WA_L_each_band_zero=True,controls=dict(leg=z.NAMES[int(np.argmin(margin[:8]))],
            ankle=z.NAMES[8+int(np.argmin(margin[8:]))],leg_reserve_Nm=min(margin[:8]),ankle_reserve_Nm=min(margin[8:])),
            signed_tau_Nm=all_t,witness=met,whole_mass= p["mass"][1]))
    save("C_端点载荷与复核.json",dict(key=KEY,pass_=len(results)==2 and all(a["pass_"] for a in results),
          calls=calls,results=results,ports=ports,axes=torque))
    def csvout(name,rows):
        if rows:
            with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
                csvw=csv.DictWriter(f,fieldnames=rows[0].keys())
                csvw.writeheader();csvw.writerows(rows)
    csvout("C_十二轴同帧.csv",torque);csvout("C_世界系接口扳手.csv",ports)
    return calls,results

