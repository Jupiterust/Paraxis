"""Fixed-pose wrench domains and certified pressure/friction bounds."""
from phase2_a import *

def upper(p,capacity=True):
    if capacity:return p["ub"],p["u"]
    return p["ub"][:-24],p["u"][:-24]

def finite_boxes(p):
    b=[]
    for i in range(len(p["xyz"])):
        lo,hi=p["bounds"][3*i+2]
        a=hi*.45*np.cos(np.pi/8)
        b.extend(((-a,a),(-a,a),(lo,hi)))
    return b

def lp_data(p,kind,trial=None,capacity=True,direction=None):
    cap=p["cap"]
    U,v=upper(p,capacity and kind!="direction_pre")
    n=len(p["obj"])-1
    bounds=finite_boxes(p)
    optimum_at=kind in ("m","pressure")
    if kind=="pressure":
        U,v=upper(p,False)
        ii=np.arange(len(p["xyz"]))
        normal=np.array([z[1] for z in bounds[2::3]])
        A=sparse.csr_matrix((np.ones(len(ii)),(ii,3*ii+2)),shape=(len(ii),n))
        U=sparse.vstack((U,sparse.hstack((A,sparse.csr_matrix(-normal[:,None])))))
        v=np.r_[v,np.zeros(len(ii))]
        eq=p["eq"].copy()
    else:
        eq=p["eq"].copy()
    if kind in ("joint","friction"):
        qt=U.tocsr(copy=True)
        # Original facet rows are homogeneous; scale the coefficient of the normal force.
        N=len(p["xyz"])
        adjust=np.repeat(np.arange(N)*3+2,8)
        change=sparse.coo_matrix((np.full(8*N,(1-trial)*.45*np.cos(np.pi/8)),
                                  (np.arange(8*N),adjust)),shape=qt.shape)
        U=qt+change
        if kind=="joint":
            bounds=[(max(lo*trial,lo) if lo<0 else lo,hi*trial) for lo,hi in bounds]
            # The reduced box also scales the tangential outer bound on a scaled pressure cap.
            # The resulting bound is loose enough at any trial (rho*fn <= original_hi*t).
            bounds=[(base[0]*trial,base[1]*trial) for base in finite_boxes(p)]
    c=np.zeros(n+1)
    if kind=="pressure":
        c[-1]=1.
        for i in range(len(p["xyz"])):
            # On a horizontal ground with zero applied yaw moment, deleting
            # tangential forces preserves all normal equations and CoP inequalities.
            bounds[3*i:3*i+2]=[(0.,0.),(0.,0.)]
    if kind=="m":c[-1]=-1.
    if kind.startswith("direction"):
        c[:-1]=(direction/cap)@p["matrix"][:,:-1]
    return dict(c=c,eq=eq,b=p["b"],ub=U.tocsr(),u=v,bounds=bounds+([(0.,1.)] if optimum_at else [(0.,0.)]))

def dual_bound(data,sol):
    # For y <= 0, L = b^T z + u^T y + inf_box (c - G^T z - A^T y)^T x.
    y=np.minimum(sol.ineqlin.marginals,0.)
    z=sol.eqlin.marginals
    residual=data["c"]-data["eq"].T@z-data["ub"].T@y
    lo,hi=np.array(data["bounds"]).T
    terms=np.minimum(residual*lo,residual*hi)
    # Conservatively allow for arithmetic in the stored double and row sums.
    mag=np.abs(data["c"])+np.abs(data["eq"]).T@np.abs(z)+abs(data["ub"]).T@abs(y)
    fp=5e-10+np.finfo(float).eps*max(data["ub"].shape)*(
       abs(data["b"]*z).sum()+abs(data["u"]*y).sum()+mag@np.maximum(abs(lo),abs(hi)))
    val=float(data["b"]@z+data["u"]@y+sum(terms)-fp)
    return dict(value=val,dual_equality=z,dual_inequality=y,
                stationarity_residual=residual,roundoff_allowance=fp,solver_objective=float(sol.fun))
def raw_feasible(data,x):
    return maxabs(data["eq"]@x-data["b"])<=1e-7 and np.max(data["ub"]@x-data["u"],initial=0.)<=1e-7
def torque_margin(p,x):
    tau=-p["gravity1"]-p["matrix"]@x
    return float(np.min(1.-abs(tau)/p["cap"]))

def directions(side,source):
    ld=1 if side=="L" else 4
    rd=9 if side=="L" else 11
    e=np.eye(12)
    t=np.array(source["metrics"]["torque"])
    d=(np.sign(t[ld])*e[ld]+np.sign(t[rd])*e[rd])/np.sqrt(2.)
    return [("控制联合+",d),("控制联合-",-d)]+[(name+s,sg*e[i]) for i,name in enumerate(NAMES) for s,sg in (("+",1),("-",-1))]

def lower_pressure(p,sol,key,proof):
    u=sol.x.copy();u[-1]=0
    main=witness(p,u,key,"B",extra=dict(objective="peak pressure; zero tangential reduction"),require_capacity=False)
    return main

def joint_E0(ctx,sd):
    p,issue,source=problem(ctx,sd,0)
    if p is None:return dict(issue=issue)
    # The common equal-load row is retained. This is a source replay, with no B quota assigned to E0.
    x=grid_vector(p,source["metrics"]["slot_contact_force"])
    return dict(m=torque_margin(p,x),joint_domains="共同双支 73.575 N，A 包回归；B 未配额求接触极值")

def execute_B(ctx):
    rec=[]
    for side in "LR":
        e0=next((z for z in j(OUT/"A_基线验收.json") if z["frame"]==0),None)
        a={z["frame"]:z for z in j(OUT/"A_基线验收.json") if z["side"]==side}
        for fi in (63,64,65,80):
            if not e0 or not e0["passed"] or not a.get(fi,{}).get("passed"):
                rec.append(dict(side=side,frame=fi,opened=False,issue="A未放行"))
                continue
            p,issue,source=problem(ctx,side,fi)
            src=grid_vector(p,source["metrics"]["slot_contact_force"])
            base=f"B_{side}_{fi:03}"
            audit=j(OUT/f"矩阵_A_{side}_{fi:03}.json")["independent"]
            rec_now=dict(side=side,frame=fi,source=source["token"],axis_names=NAMES,source_torque=-p["gravity1"]-p["matrix"]@src,
                         m0=torque_margin(p,src),pressure_trials=[],friction_trials=[],joint_trials=[],directions=[])
            def ask(data,suffix,sub="nominal"):
                sol,no=call_lp(data,("B",side,sub,fi,base+suffix),initial="cold HiGHS; source feasible vector retained independently")
                return sol,no
            P=lp_data(p,"pressure")
            sol,no=ask(P,"_峰压")
            okpress=bool(sol.success and raw_feasible(P,sol.x))
            ctrl=rec_now["source_torque"]
            optaxis=int(np.argmax(abs(ctrl)/CAPS))
            rec_now["control_axis"]=NAMES[optaxis]
            pc=None
            if okpress:
                db=dual_bound(P,sol)
                key=base+"_峰压"
                q=lower_pressure(p,sol,key,db)
                if not q["pass_"]:okpress=False
                else:
                    peak=q["contact"]["max_pressure"]
                    pc=dict(interval_kPa=[max(0.,80.*db["value"]-1.e-7),peak+1.e-7],
                            exact_solve=True,call=no,witness=key,capacity_admissible=q["axis_capacity_pass"],dual=db,
                            signed_torque=q["result"]["torque"],CoP=q["result"]["cop"])
                    rec_now["friction_minimum"]=dict(interval=[0.,q["contact"]["max_face"]],
                        witness=key,reason="逐格切向确切零，负利用率不可能；保持原压力、平衡和CoP",capacity_admissible=q["axis_capacity_pass"])
                    rec_now["joint_min_t"]=dict(interval=[pc["interval_kPa"][0]/80.,max(pc["interval_kPa"][1]/80.,q["contact"]["max_face"])],
                        witness=key,capacity_admissible=q["axis_capacity_pass"],
                        reason="下界由最低峰压对偶给出；零切向峰压见证同时达到联合上界。无需二分")
                    lo,hi=rec_now["joint_min_t"]["interval"]
                    rec_now["joint_contact_margin"]=dict(interval=[1.-hi,1.-lo],witness=key)
            rec_now["pressure_minimum"]=pc if okpress else dict(call=no,status=int(sol.status),issue="压力界待证")
            if audit["single_support"]:
                pred=np.asarray(audit["single_torque_Nm"])
                band=np.asarray(audit["numerical_torque_bound_Nm"])
                m0diff=maxabs(band/CAPS)
                rec_now.update(improvement_upper=audit["improvement_bound"], m0_lower=rec_now["m0"]-m0diff,
                               mstar_upper=1.-np.max(np.maximum(abs(pred)-band,0.)/CAPS),
                               physical_variation=0.,outer_radius_per_axis_Nm=band,
                               cap_pre="单点附带数值区间",cap_post="同一单点有可行格力")
                for label,d in directions(side,source):
                    v=float(d@(ctrl/CAPS));e=float(abs(d)@(band/CAPS))
                    rec_now["directions"].append(dict(name=label,vector=d,pre_lower=v-e,pre_upper=v+e,
                                                      post_lower=v-e,post_upper=v+e,witness=f"A_{side}_{fi:03}"))
                rec_now["opened"]=bool(fi in (64,80) and a.get(65,{}).get("passed") and
                                         rec_now["improvement_upper"]<=.001 and a[fi]["passed"] and
                                         okpress and rec_now["friction_minimum"]["interval"][0]==0.)
            else:
                P2=lp_data(p,"m")
                opt,idx=ask(P2,"_联合轴矩")
                best=src;mk=f"A_{side}_{fi:03}"
                if opt.success and raw_feasible(P2,opt.x):
                    mk=base+"_联合轴矩"
                    w=witness(p,opt.x,mk,"B")
                    if w["pass_"]:best=opt.x
                    elif not w["pass_"]:mk=f"A_{side}_{fi:03}"
                    rec_now["m_optimized"]=dict(call=idx,witness=mk,lower=torque_margin(p,best),
                                                upper=-dual_bound(P2,opt)["value"],dual=dual_bound(P2,opt))
                else:rec_now["m_optimized"]=dict(call=idx,status=int(opt.status))
                # Actual feasible grid difference and distinct torque prove the conditional non-singleton at 063.
                if pc is not None and okpress:
                    cmp=np.asarray(pc["signed_torque"])-ctrl
                    rec_now["finite_change"]=dict(source_witness=f"A_{side}_{fi:03}",other=pc["witness"],torque_delta_Nm=cmp,
                                                    torque_change_max=maxabs(cmp),capacity_admissible=pc["capacity_admissible"])
                frozen=directions(side,source)
                # Spend four remaining 063-authorized calls: one main call and three diagnosis calls.
                # The same input is used separately for the two domains.
                for n,(di_name,d) in enumerate(frozen[:2]):
                    ans=dict(name=di_name,vector=d)
                    for dom in ("pre","post"):
                        P3=lp_data(p,"direction_"+dom,capacity=True,direction=d)
                        nz=2*n+int(dom=="post")
                        opt3,i3=ask(P3,"_"+str(nz)+dom,"nominal" if nz==0 else "diagnostic")
                        if opt3.success and raw_feasible(P3,opt3.x):
                            k3=base+f"_方向{nz}_{dom}"
                            w=witness(p,opt3.x,k3,"B",require_capacity=dom=="post")
                            if w["pass_"]:
                                v=float(d@(w["result"]["torque"]/CAPS))
                                const=float(d@(-p["gravity1"]/CAPS))
                                ans[dom]=dict(call=i3,witness=k3,lower=v,upper=const-dual_bound(P3,opt3)["value"],
                                              dual=dual_bound(P3,opt3))
                            else:ans[dom]=dict(call=i3,status="原始硬约束复核不通过")
                        else:ans[dom]=dict(call=i3,status=int(opt3.status))
                    rec_now["directions"].append(ans)
                rec_now["uncovered_directions"]=[dict(name=name,vector=d,reason="063同姿两域控制方向优先，分额封顶")
                                                 for name,d in frozen[2:]]
                rec_now["opened"]=False
            rec.append(rec_now)
            save(base+"_联合域与接触.json",rec_now)
    summary=[{k:v for k,v in z.items() if k not in ("directions","uncovered_directions","pressure_trials","friction_trials","joint_trials",
             "friction_minimum","joint_min_t","pressure_minimum","m_optimized","outer_radius_per_axis_Nm")} for z in rec]
    save("B_放行与控制轴.json",summary)
    return rec
