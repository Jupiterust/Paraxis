"""Bounded directed path screening; record geometric and unloaded capacity events separately."""
from phase3 import *
from phase2_d import independent as foot_independent

# All geometric event probes are explicit unless a linear correction or LP is invoked.
BUDGET={"A":{"shared":64},"B":{"geom":96,"load":144,"join":32},"C":{"geom":96,"load":144,"join":32},
        "D":{"forward":64,"reverse":64,"shared":32}}
def run(pack,sub,key,algo,fn,initial=None,limit=500):
    seal=j(OUT/"A0_输入指纹与前置调用账.json")
    calls=readl(OUT/"求解调用.jsonl")
    assert seal["prior"]==12317 and sha(TASK)==SHA
    assert len(calls)<768 and sum(z["pack"]==pack and z["sub"]==sub for z in calls)<BUDGET[pack][sub]
    index=len(calls)+1
    hdr=dict(id=index,pack=pack,sub=sub,key=key,algorithm=algo,initial=initial,limit=limit,
             time=datetime.now(timezone(timedelta(hours=8))).isoformat())
    append("求解调用.jsonl",hdr)
    res=None
    try:
        print("solve",index,pack,sub,key,flush=True)
        res=fn()
        if res.x is not None:
            v=OUT/"求解原量";v.mkdir(exist_ok=True)
            np.savez_compressed(v/f"{index:03}.npz",x=res.x)
        return res,index
    finally:
        append("求解返回.jsonl",dict(hdr,status=None if res is None else int(res.status),
                      iterations=None if res is None else getattr(res,"nit",None),
                      message=None if res is None else str(res.message),
                      result=f"求解原量/{index:03}.npz" if res is not None and res.x is not None else None))
def lp(pack,sub,key,c,Ax=None,bx=None,Au=None,bu=None,box=None,method="highs-ipm",initial=None):
    return run(pack,sub,key,method,lambda:scipy.optimize.linprog(c,A_eq=Ax,b_eq=bx,A_ub=Au,b_ub=bu,bounds=box,method=method,
                        options=dict(maxiter=500,time_limit=24.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9)),initial)

def controls(ctx,st,cache=True):
    if st is None:return dict(regular=False,issues=["leg closure"])
    feet=m.foot_geometry(st,ctx[-1],cache)
    sigma,smins,_=m.hp.u.s.phase_margin(st)
    leg=st["motor_deg"];theta=st["theta_deg"]; a=np.rad2deg(st["angles"])
    terms=dict(leg_margin_deg=49-np.abs(leg),theta_margin_deg=10-abs(theta-90),
               roll_margin_deg=30-abs(a[:,0]),pitch_margin_deg=110-abs(a[:,1]),yaw_margin_deg=.05-abs(a[:,2]),
               passive_leg_sine_margin=sigma-.012,upper_sigma_margin=smins-.001,
               leg_closure_margin_m=5e-5-st["closure_m"],
               above_ground_proxy_m=st["st"]["xyz"][:,:3,2].min()-(.007-5e-5))
    issues=[k for k,v in terms.items() if np.min(v)<-1e-7]
    wheel=all_wheels(st,ctx[1][0])
    for W in wheel:
        if W["contact_gap_m"] < -EPS_G:issues.append(W["wheel"]+"轮胎穿地")
    if np.min(st["pressure_lowest_m"])<-EPS_G:issues.append("足板穿地")
    if any(f["k"]["stop"] for f in feet):
        issues.append("N16同支闭环")
    else:
        for f in feet:
            checks=f["resolution"]
            if (checks["rod_m"]>1e-6 or min(checks["min_B"],checks["min_A"])<=1e-11 or checks["power_W"]>1e-8):
                issues.append("N16退化或闭环")
            if cache and (f["space"]["hits"] or (f["space"]["min_side_mm"] is not None and f["space"]["min_side_mm"]<=0.)):
                issues.append("N16具名代理实证或跨轮同侧通道")
    def fc(f):
        return dict(pose_q=f["q"],angle=f.get("angle_deg"),resolution=f.get("resolution"),
                    spatial=f.get("space"),branch=f["k"].get("assembly_sign"))
    return dict(regular=True,issues=issues,body=body_pose(st),stance=st["stance"],angles=leg,theta=theta,
                clearance=terms,st_ankle_deg=a,sole_R=st["orientation"],sole_gap_m=st["pressure_lowest_m"],
                wheels=wheel,foot=[fc(f) for f in feet])
def state_general(ctx,x,sole):
    cfg,bundle=ctx[:2]
    st=m.hp.u.s.pose(bundle[0],bundle[1],np.asarray(sole),np.asarray(x),bundle[3],bundle[4])
    return m.hp.u.c.centered_state(st,bundle[0])
def rot(x):
    return Rotation.from_euler("xyz",x[2:5]*[1,-1,1])
def make_track(ctx):
    e,w=two_endpoint(ctx)
    s80=phase2_key("L","80")
    u,_,_=nr.key_state(ctx,"L",80,np.asarray(s80["x_world_m_rad"]))
    return dict(start=u,end=w,E=e,st80=s80,initial_left_sole=e["stance"][0],initial_right_sole=e["stance"][1])
def parameters(tr,route,s,delta=None):
    F=tr["E"] if route=="B2" else tr["start"]
    A,B=(tr["end"],F) if route[0]=="C" else (F,tr["end"])
    a,b=body_pose(A),body_pose(B)
    a0,a1=rot(a),rot(b)
    r=Rotation.from_rotvec(s*(a1*a0.inv()).as_rotvec())*a0
    x=(1.-s)*a+s*b
    x[2:5]=r.as_euler("xyz")*[1,-1,1]
    feet=(1.-s)*np.asarray(A["stance"])+s*np.asarray(B["stance"])
    locks=[]
    if route=="B1":locks=[0]
    if route=="B2":locks=[0,1]
    for g in locks:
        feet[g]=np.asarray(A["stance"][g])
    if s==1. and route in ("B1","B2"):
        # Endpoint is a distinct locked pose. No contact switch is presumed at this endpoint.
        flags="固定足原地的入口段延伸。450 原快照另行对照"
    else:flags=None
    nominal_body=x.copy();nominal_feet=feet.copy()
    if delta is not None:
        d=np.asarray(delta)
        x=nr.shifted(x,d[:6]*[20/3,20/3,20/3,12,12,12])
        for k in range(2):
            if k not in locks:feet[k]+=d[6+3*k:9+3*k]*.020
    return x,feet,nominal_body,nominal_feet,flags

def node(ctx,tr,route,s,delta=None,detail=True):
    x,sole,anchor,fa,local=parameters(tr,route,s,delta)
    st=state_general(ctx,x,sole)
    ct=controls(ctx,st,detail)
    ct.update(route=route,s=s,anchor=anchor,sole_anchor=fa,body_offset=nr.correction(x,anchor),
              sole_offset_mm=1000.*(sole-fa),local=local,requested_pose=x,requested_sole=sole)
    if detail:
        ct["archive_endpoint_semantics"]="锁定的450快照用 handoff 独立回放。入口足印保持时参考端点不能自动切换。"
    return st,ct
def normalized_move_terms(ctx,tr,route,s,u):
    x,feet,_,_,_=parameters(tr,route,s,u)
    st=state_general(ctx,x,feet)
    if st is None:return None
    R=st["st"];a=np.rad2deg(st["angles"]);ss,sv,_=m.hp.u.s.phase_margin(st)
    wheels=all_wheels(st,ctx[1][0])
    terms=np.r_[(49-np.abs(st["motor_deg"]))/5.,(10-abs(st["theta_deg"]-90)).ravel()/5.,
           (30-abs(a[:,0]))/8.,(110-abs(a[:,1]))/8.,(.05-abs(a[:,2]))/.05,
           (ss-.012).ravel()*5.,(sv-.001).ravel(),[w["contact_gap_m"]*50 for w in wheels],st["pressure_lowest_m"]*50]
    return terms
def correction(ctx,tr,route,s,contact_seed=None):
    d0=np.zeros(12)
    g0=normalized_move_terms(ctx,tr,route,s,d0)
    if g0 is None:return None,dict(issue="零偏差闭环不可用；无可沿用的本点原装配支线性化")
    sample_step=.001
    dy=[]
    for dd in np.eye(12)*sample_step:
        gp=normalized_move_terms(ctx,tr,route,s,dd)
        gm=normalized_move_terms(ctx,tr,route,s,-dd)
        if gp is None or gm is None:return None,dict(issue="闭环边界无法取得同支局部差商")
        dy.append((gp-gm)/(2*sample_step))
    A=np.array(dy).T
    g0=np.asarray(g0)
    # One linearized minimax solve with a small normalized L1 displacement tie-breaker.
    # No nonlinear line search. A requested contact constraint is enforced only locally.
    E=np.eye(12)
    n=len(g0)
    U=np.vstack((np.c_[-A,-np.ones(n),np.zeros((n,12))],
                 np.c_[E,np.zeros(12),-E],np.c_[-E,np.zeros(12),-E]))
    rhs=np.r_[g0,np.zeros(24)]
    aeq=None;beq=None
    if contact_seed is not None:
        w=contact_seed
        wi=[len(g0)-2-4+v for v in w if v<4]
        fi=[len(g0)-2+v-4 for v in w if v>=4]
        rows=wi+fi
        if rows:
            aeq=np.c_[A[rows],np.zeros((len(rows),13))]
            beq=-g0[rows]
    boxes=[(-1.,1.)]*12+[(0.,None)]+[(0.,1.)]*12
    pack=route[0]
    ans,idx=lp(pack,"geom",f"{route}/{s:.8f}/一次线性校正",np.r_[np.zeros(12),1.,np.full(12,1e-4)],
             aeq,beq,U,rhs,boxes,initial=dict(delta=d0,raw_geometry_constraints=g0,required_contacts=contact_seed))
    if not ans.success:return None,dict(call=idx,status=int(ans.status),issue="有限线性化候选未取得")
    return ans.x[:12],dict(call=idx,status=int(ans.status),linear_residue=ans.x[12],contact_seed=contact_seed,step=sample_step)

def unique_zero_load(ctx,st,info):
    # For one support on horizontal ground with all other loads exactly zero,
    # external contact wrench is uniquely minus global gravity.
    if st is None or not info.get("regular"):return None
    fc=m.foot_geometry(st,ctx[-1],False)
    if any(f["k"]["stop"] for f in fc):return None
    if abs(st["pressure_lowest_m"][0])>1e-7:return None
    p=m.prepare(st,ctx,fc,("E",""),weak=1)
    dc=a2.independent_wrench_map(p)[0]
    W=-p["mass"][1]["gravity_world_origin"]
    tau=-p["gravity1"]+dc@W
    lower=np.min(1.-abs(tau)/CAP)
    uncertainty=maxabs((np.abs(dc)@np.r_[[1e-5]*3,[1e-6]*3]+1.e-6)/CAP)
    co=(p["mass"][1]["CG_m"]-st["stance"][0])@st["orientation"][0]
    edge=1000*min(co[0]+.15,.03-co[0],co[1]+.05,.05-co[1])
    hard=maxabs(np.maximum(abs(tau)-CAP,0.))
    return dict(tau=tau,axis=NAMES[int(np.argmax(abs(tau)/CAP))],normalized=lower,
                uncertainty=uncertainty,cap_gap_Nm=hard,force_world=W[:3],moment_world=W[3:],
                cop_edge_mm=edge,fixed_geometry="其余外载全构造为零，单足合扳手唯一，未调用配载",
                over_cap_proven=bool(lower+uncertainty<0.),
                cop_fails_proven=bool(edge<5.-1e-5),
                wheel_loads_N=np.zeros((4,3)))

def cover(ctx,tr,route):
    coarse=[]
    for s in (0.,.25,.5,.75,1.):
        st,res=node(ctx,tr,route,s)
        if route=="B1":
            res["zero_wheel_necessary"]=unique_zero_load(ctx,st,res)
        coarse.append(res)
        print(route,s,res.get("issues"), [(x["wheel"],round(1000*x["contact_gap_m"],2)) for x in res.get("wheels",[])],
              res.get("zero_wheel_necessary",{}).get("normalized") if res.get("zero_wheel_necessary") else None,flush=True)
    return coarse

if __name__=="__main__":
    assert j(OUT/"A_放行决策.json")["conditional_analysis"]
    c=context();t=make_track(c)
    bag={r:cover(c,t,r) for r in ("B1","C1")}
    save("BC_首选两向粗扫_零偏差.json",bag)
