"""Finite B/C route gates and D independent quasi-static checks."""
from phase3_route import *

def read_pose(data,ctx):
    return state_general(ctx,data["requested_pose"],data["requested_sole"])

def mixed(ctx,st,foot_flags,wheel_set):
    wheels=all_wheels(st,ctx[1][0])
    nids=set(wheel_set)
    target=tuple(("E" if foot_flags[i] else "")+("W" if 2*i in nids else "")+("A" if 2*i+1 in nids else "") for i in range(2))
    if not any(target):return None
    fc=m.foot_geometry(st,ctx[-1],False)
    if any(f["k"]["stop"] for f in fc):return None
    p=m.prepare(st,ctx,fc,target)
    if p is None or p["system"]["point_count"]==0:return None
    mats=p["system"]["points"]
    n=len(mats)
    if p["mode"]==("WA","WA"):
        # Generic mixed modes must use the same original row scaling but
        # apply the 10 N auxiliary threshold only when explicitly verifying A_C_450.
        drop=4
    else:drop=0
    eq=p["eq"].copy();b=p["b"].copy()
    position=p["xyz"]
    Ntot=len(p["obj"])
    obj=p["obj"]
    U=p["ub"].tocsr()
    u=p["u"]
    if drop:U=sparse.vstack((U[:-(24+drop)],U[-24:]));u=np.r_[u[:-(24+drop)],u[-24:]]
    bounds=list(p["bounds"])
    for k,(j0,role,band,r,_) in enumerate(mats):
        if role:
            if abs(r[2])>EPS_G:
                bounds[3*k:3*k+3]=[(0.,0.)]*3
            else:
                bounds[3*k:3*k+3]=[(0.,0.),(0.,0.),(0.,None)]
    p.update(bounds=bounds,ub=U,u=u)
    return p

def true_contacts(info):
    wh=[i for i,w in enumerate(info.get("wheels",[])) if abs(w["contact_gap_m"])<=EPS_G]
    ft=[abs(k)<=EPS_G for k in info.get("sole_gap_m",[1,1])]
    return ft,wh

def verify_solution(ctx,p,xf):
    st=p["st"]
    y=m.evaluate(p,xf)
    w0=xf[:-1].reshape(-1,3)
    cords=p["xyz"]
    wheels=all_wheels(st,ctx[1][0])
    # Aggregate mixed contacts at their actual point. Supply ankle contacts
    # only from the sole; wheel loads project through CPE at their centers once.
    D=a2.independent_wrench_map(p)
    W=np.zeros((2,6))
    drive=-p["gravity1"].copy()
    for work in (0,1):
        loc=np.flatnonzero((p["legs"]==work)&(p["roles"]==0))
        W[work,:3]=np.sum(w0[loc],axis=0)
        W[work,3:]=np.sum(np.cross(cords[loc],w0[loc]),axis=0)
        drive+=D[work]@W[work]
        v=st["st"]
        for k in (1,2):
            g=np.flatnonzero((p["legs"]==work)&(p["roles"]==k))
            F=np.sum(w0[g],axis=0)
            M=np.sum(np.cross(cords[g]-v["xyz"][work,k+3],w0[g]),axis=0)
            drive[4*work:4*work+4]-=v["dec"][work]@(v["J"][work,k+3].T@F+v["AA"][work].T@M)
    wrenches=[]
    for i,w in enumerate(wheels):
        k=np.flatnonzero((p["legs"]==i//2)&(p["roles"]==1+i%2))
        resultant=w0[k].sum(axis=0)
        Mm=np.sum(np.cross(cords[k]-w["center"],w0[k]),axis=0)
        tau=-w["axis"]@Mm
        wrenches.append(dict(**w,modes="理想零切向自由轴静力对照" if abs(tau)<1e-6 else "需轴矩，能力未知",
             resultant_N=resultant,force_points_m=cords[k],forces_N=w0[k],axis_torque_Nm=tau,
             mu_required=np.linalg.norm(resultant[:2])/resultant[2] if resultant[2]>1e-8 else None,
             shaft_force_reaction_N=-resultant,host_torque_Nm=-tau,
             wheel_phase=None,roll_arc_m=None,positive_gap_zero_force_exact=bool(w["contact_gap_m"]<=EPS_G or maxabs(resultant)==0.)))
    ex=[]
    for l,foot in enumerate(p["feet"]):
        E=foot["E"]; foot["yaw_axis_world"]=st["axes"][l,2]
        eq=m.ankle_independent(foot,W[l,:3],W[l,3:]-np.cross(E,W[l,:3]),l)
        ex.append(eq)
    ct=a2.contact_checks(p,xf)
    co=y["cop"]
    passed=bool(y["pass_"] and maxabs(drive-y["torque"])<=1e-6 and
                 maxabs(np.r_[ex[0]["tau"],ex[1]["tau"]]-y["torque"][8:])<=1e-6 and
                 all(r["positive_gap_zero_force_exact"] for r in wrenches) and
                 all(abs(r["axis_torque_Nm"])<=1e-6 for r in wrenches))
    return dict(pass_=passed,metrics=y,corrected_interfaces=ex,full_contact=ct,
                all_wheels=wrenches,load_mode=p["mode"],independent_joint_error=maxabs(drive-y["torque"]),
                angle_deg=y["axes_deg"],curve_deg=y["N16_deg"],joint_margin=y["margin"],body=body_pose(st),
                control_axis=NAMES[int(np.argmin(1.-abs(y["torque"])/CAP))],
                note="零切向轴矩静力模型；滚动、真实支座、夹持及停靠未由此证明")
def stat(ctx,st,info,pack,sub,key,force_no_wheels=False,method="highs-ipm",minimum_ends=False):
    if st is None or not info.get("regular"):return dict(key=key,passed=False,issue="闭环")
    foot, wh=true_contacts(info)
    if force_no_wheels:wh=[]
    if any(z< -EPS_G for z in info["sole_gap_m"]):return dict(key=key,passed=False,issue="足板穿地")
    if not foot[0] and not foot[1] and not wh:
        return dict(key=key,passed=False,issue="无实际接触，三向力构造为零，合重力差147.15N")
    problem=mixed(ctx,st,foot,wh)
    if problem is None:return dict(key=key,passed=False,issue="无实际接触变量或踝闭环失配")
    ub=problem["ub"];u=problem["u"];sol0=problem["system"]
    if minimum_ends:
        # Only in this A/D endpoint, not in transitional contact.
        forces=sol0["force"][:,:,2]
        ub=sparse.vstack((ub,-sparse.csr_matrix(forces[:,2])))
        u=np.r_[u,-10.,-10.]
    sol,call=lp(pack,sub,key,problem["obj"],problem["eq"],problem["b"],ub,u,problem["bounds"],
                 method=method,initial=dict(pose=info.get("requested_pose",info["body"]),candidate_support=wh,foot=foot))
    ans=dict(key=key,passed=False,call=call,status=int(sol.status),message=sol.message,foot=foot,wheels=wh)
    if sol.success:
        ret=verify_solution(ctx,problem,sol.x)
        ans.update(passed=ret["pass_"],m=sol.x[-1],witness=ret)
    save("同帧/"+key+".json",ans)
    return ans

def single_obs(ctx,tr,route,s,minimum=True):
    st,ct=node(ctx,tr,route,s,detail=False)
    if route=="B1":ct["zero_wheel_necessary"]=unique_zero_load(ctx,st,ct)
    return st,ct
def gap(dat):
    return min((v["contact_gap_m"] for v in dat.get("wheels",[])),default=None)

def probe_gap(ctx,tr,route,left,right,book,purpose,predicate):
    initial=(float(left),float(right))
    for depth in range(8):
        if len(book)>=24 or right-left<=1/256:break
        s=(left+right)*.5
        _,z=single_obs(ctx,tr,route,s)
        row=dict(route=route,purpose=purpose,depth=depth+1,s=s,
                 min_wheel_gap_m=gap(z),regular=z["regular"],node=z,
                 method="二分，只调用显式运动学与重力映射")
        if not z["regular"]:
            row["predicate"]=None;book.append(row)
            break
        act=predicate(z);row["predicate"]=act;book.append(row)
        if act:
            right=s
        else:
            left=s
    return dict(initial=initial,final=[left,right],width=right-left,sense="布点阈值括界；率先事件仅限已查方向与锚线")

def check_routes(ctx,tr):
    base=j(OUT/"BC_首选两向粗扫_零偏差.json")
    probes={"B":[],"C":[]}
    corrected=[]
    endpoint=j(OUT/"A_450端点原键重建.json")
    e0,ww=two_endpoint(ctx)
    previous=OUT/"同帧"/"A_450四轮垂直反力独立.json"
    a450=j(previous) if previous.exists() else stat(ctx,ww,controls(ctx,ww,True),"A","shared","A_450四轮垂直反力独立",minimum_ends=True)
    s80,tr80=single_obs(ctx,tr,"B1",0.)
    prior=tr["st80"]
    if maxabs(prior["result"]["torque"]-np.array(tr80["zero_wheel_necessary"]["tau"]))>=1e-6:
        raise RuntimeError("Phase II 080 basis")
    b=base["B1"]
    cap=probe_gap(ctx,tr,"B1",0.,.25,probes["B"],"零轮载容量先到",lambda q:bool(q["zero_wheel_necessary"]["over_cap_proven"]))
    first=probe_gap(ctx,tr,"B1",.75,1.,probes["B"],"几何轮首触",lambda q:gap(q)<=EPS_G)
    raw0={}
    for lbl,si in (("容量两侧前",cap["final"][0]),("容量两侧后",cap["final"][1]),
                   ("轮触地前",first["final"][0]),("轮触地位",first["final"][1])):
        st,info=node(ctx,tr,"B1",si)
        info["zero_wheel_necessary"]=unique_zero_load(ctx,st,info)
        raw0[lbl]=info
    # The authorized local correction at the separating capacity row, and
    # at the first coarse witness of overload, stays within the original absolute window.
    for s in (cap["final"][1],.25,.5,.75):
        d,met=correction(ctx,tr,"B1",s)
        row=dict(route="B1",s=s,correction=met)
        if d is not None:
            st,res=node(ctx,tr,"B1",s,d)
            res["zero_wheel_necessary"]=unique_zero_load(ctx,st,res)
            row["candidate"]=res
        corrected.append(row)
    b_def=raw0["容量两侧后"]["zero_wheel_necessary"]["over_cap_proven"] and gap(raw0["容量两侧后"])>EPS_G
    reverse=base["C1"]
    no_support=next(k for k in reverse if k["s"]>0 and k["regular"] and min(k["sole_gap_m"])>EPS_G and gap(k)>EPS_G)
    # Ask for a supported wheel on the lifted, wheel-only approach. Each
    # node receives at most one correction, referencing its original anchor.
    for s in (1/256,.25,.5,.75):
        d,met=correction(ctx,tr,"C1",s,[0,1,2,3])
        row=dict(route="C1",s=s,correction=met)
        if d is not None:
            st,info=node(ctx,tr,"C1",s,d)
            row["candidate"]=info
            ft,wh=true_contacts(info)
            if (any(ft) or wh) and not info["issues"]:
                row["static"]=stat(ctx,st,info,"C","load",f"C1_{s:g}_修正零切向")
                row["static"]=dict((k,v) for k,v in row["static"].items() if k!="witness")
        corrected.append(row)
    start_bracket=probe_gap(ctx,tr,"C1",0.,.25,probes["C"],"四轮离地且双足无支撑先出现",
                             lambda z:min(z["sole_gap_m"])>EPS_G and gap(z)>EPS_G)
    # Opening the fallback is justified by observed absence of any support,
    # not by nonlinear solver status or the unknown physical bridge.
    all_routes={"B1":b,"C1":reverse}
    if b_def:
        all_routes["B2"]=cover(ctx,tr,"B2")
        for si in (.25,.5,.75,1.):
            st,info=node(ctx,tr,"B2",si,detail=False)
            if st is None or info["issues"] or gap(info)>EPS_G:
                d,met=correction(ctx,tr,"B2",si)
                u=dict(route="B2",s=si,correction=met)
                if d is not None: u["candidate"]=node(ctx,tr,"B2",si,d)[1]
                corrected.append(u)
            if st is not None and not info["issues"] and gap(info)>EPS_G:
                z=stat(ctx,st,info,"B","load",f"B2_{si:g}_双足无轮载",force_no_wheels=True)
                info["static"]={k:v for k,v in z.items() if k!="witness"}
                all_routes["B2"][int(si*4)]=info
    if no_support:
        all_routes["C2"]=cover(ctx,tr,"C2")
        for si in (.25,.5,.75):
            d,met=correction(ctx,tr,"C2",si,[4])
            u=dict(route="C2",s=si,correction=met)
            if d is not None:
                st,info=node(ctx,tr,"C2",si,d)
                u["candidate"]=info
                ft,wh=true_contacts(info)
                if (any(ft) or wh) and not info["issues"]:
                    ss=stat(ctx,st,info,"C","load",f"C2_{si:g}_首足零切向")
                    u["static"]={k:v for k,v in ss.items() if k!="witness"}
            corrected.append(u)
    # D explicitly checks the last physically available anchors, without
    # authorizing use of nonzero wheel load before forward reachability.
    b80=stat(ctx,s80,tr80,"D","forward","D_B1_080原步独立",True,method="highs-ds")
    d450=stat(ctx,ww,controls(ctx,ww,True),"D","shared","D_450原键独立",method="highs-ds",minimum_ends=True)
    D0,D1=map(lambda i:raw0[i],("容量两侧后","轮触地位"))
    proofs=[]
    for key,z in (("容量两侧后",D0),("轮触地位",D1)):
        st=read_pose(z,ctx)
        check=unique_zero_load(ctx,st,z)
        proofs.append(dict(key=key,s=z["s"],original=z["zero_wheel_necessary"],replica=check))
    sans=source1("A_C_000")
    E0=j(OUT/"A_063点5跨版本全格力及凸组合.json")
    save("BCD_两向接触及容量门槛.json",dict(routes=all_routes,probes=probes,one_correction=corrected,B1_necessary=raw0,
         B1_order=dict(angle_info="所有腿/踝窗口逐帧另表",capacity=cap,geometry=first,control_block_confirmed=b_def),
         C1_contact_disconnection=dict(s=no_support["s"],s_bracket=start_bracket,foot_gap=no_support["sole_gap_m"],
             known_min_wheel_gap_m=gap(no_support),body=no_support["body"]),
         forward_secondary_allowed=b_def,reverse_secondary_allowed=bool(no_support),
         endpoint450_A={k:v for k,v in a450.items() if k!="witness"},
         endpoint450_D={k:v for k,v in d450.items() if k!="witness"},
         continued_080_D={k:v for k,v in b80.items() if k!="witness"},
         independent_overload_bound=proofs,A0635=[(z["side"],z["passed"]) for z in E0],
         front_cover="E0 至 063.5 用阶段 I 有限见证，063.5 定姿交接，接至阶段 II 080",
         reverse_cover="450 原端点孤立静力与分体反力；原足式段另见阶段 I/II"))
    return all_routes

if __name__=="__main__":
    assert j(OUT/"A_放行决策.json")["conditional_analysis"]
    ctx=context()
    tr=make_track(ctx)
    check_routes(ctx,tr)
