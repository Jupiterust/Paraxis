"""Matched sagittal geometry study with exact sole verification for both legs."""
import argparse
from functools import lru_cache
from center_core import *
from center_replay import geometry_checks, mirror

SOLES=s.FOOT_LIMITS
dirs=j.p.NORM
SUPPORT=j.p.support_value(TOTAL)/TOTAL
BODY=s.COORD_SCALE


def encoded(x):
    return (np.asarray(x)-s.E0)/BODY


def parity(side):
    return np.ones(6) if side=="R" else BODY_MIRROR


def coP_fixed(st,k,cg):
    return ((np.r_[cg[:2],0.]-st["stance"][k])@st["orientation"][k])[:2]


def ankle_index(support):
    return 1 if support=="R" else 0


def stand_checks(log,cfg,setup,seeds):
    des,sc,feet,law,nt=setup
    if des is None:
        return dict(status="archive_branch_rebuild_failed",accepted=False)
    st=pose_at(cfg,des,sc,feet,law,nt,seeds["E0"]["pose"])
    if st is None:
        return dict(status="closed_neutral_unreachable",accepted=False)
    a=assess(log,cfg["id"]+"/E0",st,des,law,min_initial=True,certificate=True)
    if a["accepted"]:
        a["E0_invariants"]=dict(theta_deg=st["theta_deg"],legs_parallel_cosine=float(
                      st["st"]["gg"]["norm"][0,0]@st["st"]["gg"]["norm"][0,1]),
                      absolute_sole_O_xy_error_mm=float(abs(st["stance"][:,:2]-st["st"]["hip"][:,:2]).max()*1000.))
        a["geometry_invariants"]=geometry_checks(st,des)
    a["mass_model"]=st["mass_definition"]
    return a


def optimize_zero(log,cfg,setup,side,init,lift,tag,iterations,placement):
    des,sc,feet,law,nt=setup
    st_at=lambda b:pose_at(cfg,des,sc,feet,law,nt,b,side=side,lift=lift,placement=placement)
    k=ankle_index(side)
    @lru_cache(maxsize=112)
    def data(key):
        st=st_at(key)
        if st is None:
            return np.full(8,100.),np.full(9,-50.),np.full(4,-1.),np.full(len(dirs),-1.)
        cg,gm,foot,*_=s.load_setup(st)
        xy=coP_fixed(st,k,cg)
        f=np.zeros((2,3));f[k,2]=TOTAL
        lever=np.cross(np.r_[cg[:2],0.]-st["E"],f)
        tau,*_=s.map_components(st,f,lever,gm,foot)
        return tau.ravel(),s.geometry_values(st),np.r_[xy-SOLES[0],SOLES[1]-xy],SUPPORT-dirs@xy
    def condition(val):
        tau,geom,cop,h=data(tuple(val[:6]*BODY+s.E0))
        return np.r_[geom,cop/.025,(h-1e-8)/.025,val[6]-tau/20.,val[6]+tau/20.]

    p=np.r_[encoded(init),np.max(abs(data(tuple(init))[0]))/20.+.01]
    lim=np.vstack(((s.BOUNDS-s.E0[:,None])/BODY[:,None],[0.,5.]))
    p=np.clip(p,lim[:,0],lim[:,1])
    trail=[]
    def logstep(a):
        trail.append([len(trail)+1,*((a[:6]*BODY+s.E0).tolist()),a[6]*20.,condition(a).min()])
    opt=log.run("SLSQP_single_wrench_with_normal_hull",tag,j.minimize,lambda v:v[6],p,method="SLSQP",
                bounds=lim,constraints={"type":"ineq","fun":condition},callback=logstep,
                options={"maxiter":iterations,"ftol":3e-10,"eps":1e-8})
    point=opt.x[:6]*BODY+s.E0
    return point,dict(status=int(opt.status),iterations=opt.nit,evals=opt.nfev,cap_iter=iterations,
              score_Nm=float(opt.x[6]*20.),min_test_margin=float(condition(opt.x).min()),message=opt.message,steps=trail)


def optimize_partial(log,cfg,setup,side,init,tag,iterations,placement,prior_load=None):
    des,sc,feet,law,nt=setup
    k=ankle_index(side)
    @lru_cache(maxsize=96)
    def state(key):
        return pose_at(cfg,des,sc,feet,law,nt,key,side=side,placement=placement)

    def ineq(y):
        st=state(tuple(y[:6]*BODY+s.E0))
        if st is None:return np.full(9+8+16+2*len(dirs),-40.)
        weights=np.array([y[6],1-y[6]]) if k==1 else np.array([1-y[6],y[6]])
        q=y[7:].reshape(2,2)*.10
        vertical=np.c_[np.zeros((2,2)),weights*TOTAL]
        positions=np.c_[weights[:,None]*st["stance"][:,:2]+q,np.zeros(2)]
        moments=np.cross(positions-weights[:,None]*st["E"],[0.,0.,TOTAL])
        _,g,h,*_=s.load_setup(st)
        tau,*_=s.map_components(st,vertical,moments,g,h)
        limits=np.r_[(j.p.support_value(TOTAL*weights[0])-TOTAL*dirs@q[0]),
                     (j.p.support_value(TOTAL*weights[1])-TOTAL*dirs@q[1])]
        return np.r_[s.geometry_values(st),(q-weights[:,None]*SOLES[0]).ravel()/.02,
               (weights[:,None]*SOLES[1]-q).ravel()/.02,
               (CAP-tau.ravel())/2.,(CAP+tau.ravel())/2.,limits/3.]

    def eq(y):
        st=state(tuple(y[:6]*BODY+s.E0))
        if st is None:return np.full(2,40.)
        w=np.array([y[6],1-y[6]]) if k==1 else np.array([1-y[6],y[6]])
        foot=w@st["stance"][:,:2]+y[7:].reshape(2,2).sum(axis=0)*.10
        return (foot-st["st"]["cg"][:2])/.10

    st=state(tuple(init))
    if st is None:
        total_p=np.array([-.04,.005,-.96,.03])
        y=np.r_[encoded(init),.1,total_p]
    else:
        shares=np.array([.09,.91]) if k==1 else np.array([.91,.09])
        q=shares[:,None]*np.array([[-.105,.023],[-.105,.023]])
        if k==0:q[:,1]*=-1
        if prior_load and prior_load["accepted"]:
            shares=np.asarray(prior_load["foot_load_N"])[:,2]/TOTAL
            for i,p in enumerate(prior_load["CoP_world_m"]):
                if p is not None:q[i]=shares[i]*(np.asarray(p)[:2]-st["stance"][i,:2])
        y=np.r_[encoded(init),shares[1-k],q.ravel()/.10]
    bounds=np.vstack(((s.BOUNDS-s.E0[:,None])/BODY[:,None],[0.,1.],np.tile([-1.5,1.5],(4,1))))
    y=np.clip(y,bounds[:,0],bounds[:,1])
    hit=log.run("SLSQP_vertical_predictor_full_pressure_support",tag,j.minimize,lambda z:z[6],y,method="SLSQP",
              bounds=bounds,constraints=({"type":"ineq","fun":ineq},{"type":"eq","fun":eq}),
              options={"maxiter":iterations,"ftol":1e-9,"eps":1e-8})
    return hit.x[:6]*BODY+s.E0,dict(status=int(hit.status),iterations=hit.nit,evals=hit.nfev,cap_iter=iterations,
                  predicted_N=float(hit.x[6]*TOTAL),message=hit.message,min_test_margin=float(ineq(hit.x).min()),
                  advertised_eq_residual=float(abs(eq(hit.x)).max()))

def side_tests(log,cfg,setup,seeds,side,placement=ZERO):
    des,sc,feet,law,nt=setup
    output=[]
    fixed_positive={}
    cur=read("执行登记与输入指纹.json")["outer_iters"]

    def record(event,trial,x,lift,partial=False,search=None):
        key=f"{cfg['id']}/{side}/{trial}/{event}"
        st=pose_at(cfg,des,sc,feet,law,nt,x,side,lift,placement)
        res=assess(log,key,st,des,law,side,lift,zero=not partial,cap=CAP if partial else 100.,
                   objective="left" if partial else "peak",certificate=True)
        entry=dict(name=cfg["id"],support=side,event=event,trial=trial,pose=x,raise_m=lift,record=res,outer=search)
        if res["accepted"]:
            entry["closure_geometry"]=geometry_checks(st,des)
            if partial:fixed_positive[trial]=res
        output.append(entry)
        return res

    pair=[("ground","ground",0.),("air","air",.005),("air","air_refined",.005)]
    for group,name,lift in pair:
        record(group,"fixed_"+name,np.asarray(seeds[name]["pose"])*parity(side),lift)
    for name in ("ground","partial"):
        val=np.asarray(seeds[name]["pose"])*parity(side)
        record("remaining","fixed_"+name,val,0.,True)
        if name=="partial":record("ground","zero_at_partial_seed",val,0.)
    for group,name,lift in (("ground","ground",0.),("air","air_refined",.005)):
        xbase=np.asarray(seeds[name]["pose"])*parity(side)
        x,trace=optimize_zero(log,cfg,setup,side,xbase,lift,f"{cfg['id']}/{side}/opt_{group}",cur[group],placement)
        record(group,"local",x,lift,search=trace)
        if group=="ground":record("remaining","evaluate_at_zero_local",x,0.,True)
    x,trace=optimize_partial(log,cfg,setup,side,np.asarray(seeds["partial"]["pose"])*parity(side),
         f"{cfg['id']}/{side}/opt_remaining",cur["partial"],placement,fixed_positive.get("fixed_partial"))
    record("remaining","local",x,0.,True,trace)
    # A zero-load witness under the formal cap needs a separately assembled
    # right-only pressure system; certify only when it is relevant.
    for event in ("ground","air"):
        valid=[x for x in output if x["event"]==event and x["record"]["accepted"]
               and x["record"]["peak_Nm"]<=CAP+1e-7]
        if not valid:continue
        first=min(valid,key=lambda x:x["record"]["peak_Nm"])
        st=pose_at(cfg,des,sc,feet,law,nt,first["pose"],side,first["raise_m"],placement)
        first["check_under_formal_cap"]=assess(log,f"{cfg['id']}/{side}/{event}_11.16",st,des,law,side,
              first["raise_m"],zero=True,basis="highs-ds",certificate=True)
    return output


def evaluate_variants(ledger,cfgs,file):
    assert read("A关口成对回归.json")["passed"]
    reg=read("执行登记与输入指纹.json")
    seeds=reg["seeds"]
    with n.free_roll_model():
        for cfg in cfgs:
            setup=case_setup(cfg)
            with ledger.in_variant(cfg["id"]):
                out=stand_checks(ledger,cfg,setup,seeds)
                emit(file,dict(config=cfg,phase="E0",**out))
    for cfg in cfgs:
        with n.free_roll_model(),ledger.in_variant(cfg["id"]):
            setup=case_setup(cfg)
            if setup[0] is None:
                emit(file,dict(config=cfg,phase="not_run",reason="initial planar branch unavailable"))
                continue
            for side in ("R","L"):
                arr=side_tests(ledger,cfg,setup,seeds,side)
                for case in arr:emit(file,dict(case,phase="E1"))
                v=[x for x in arr if x["record"]["accepted"]]
                print(cfg["id"],side,[(phase,min((x["record"]["unload_normal_N"] if phase=="remaining" else
                       x["record"]["peak_Nm"] for x in v if x["event"]==phase),default=None))
                         for phase in ("remaining","ground","air")],flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("set",choices=("single","combo"))
    k=ap.parse_args().set
    if k=="single":
      evaluate_variants(Ledger("geometry","单变量"),read("执行登记与输入指纹.json")["configurations"],"B单变量逐案.jsonl")
    else:
      combo=read("B组合选择登记.json")["chosen"]
      if combo:evaluate_variants(Ledger("geometry","组合"),[x["config"] for x in combo],"B组合逐案.jsonl")

