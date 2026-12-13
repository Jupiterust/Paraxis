"""Eight preregistered bounded endpoint starts and exact pressure rechecks."""
import argparse
from scipy.optimize import minimize

from single_core import *


def optimize_single(des,sc,feet,law,neutral,x0,ledger,label,total=15.,method="body_only"):
    @lru_cache(maxsize=82)
    def evaluate(x):
        state=pose(des,sc,feet,x,law,neutral)
        if state is None:
            return np.full(8,90.),np.full(4,-.4),np.full(9,-40.)
        torque,margin=analytic_single(state,total,method)
        return torque,margin,geometry_values(state)

    def constraints(z):
        t,c,g=evaluate(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        return np.r_[g,c/.025,z[-1]-t/20.,z[-1]+t/20.]

    uv=(np.asarray(x0)-BODY_ORIGIN)/COORD_SCALE
    x=np.r_[uv,max(abs(evaluate(tuple(x0))[0]))/20.+.02]
    bounds=np.vstack(((BOUNDS-BODY_ORIGIN[:,None])/COORD_SCALE[:,None],[0.,5.]))
    x=np.clip(x,bounds[:,0],bounds[:,1])
    trace=[]
    def callback(z):
        margins=constraints(z)
        trace.append(dict(iteration=len(trace)+1,pose=z[:6]*COORD_SCALE+BODY_ORIGIN,
                          epigraph_Nm=z[-1]*20.,minimum_scaled_constraint=float(margins.min())))

    fit=ledger.run("SLSQP_epigraph","optimal_zero/"+label,minimize,lambda z:z[-1],x,
                   method="SLSQP",bounds=bounds,constraints={"type":"ineq","fun":constraints},
                   callback=callback,options={"maxiter":160,"ftol":1e-10,"eps":1e-7})
    best=fit.x[:6]*COORD_SCALE+BODY_ORIGIN
    cov=dict(optimizer_status=fit.status,optimizer_message=fit.message,iterations=fit.nit,
             objective_evals=fit.nfev,unique_geometry_trials=evaluate.cache_info().misses,
             min_scaled_constraint=float(constraints(fit.x).min()),optimizer_epigraph_Nm=fit.x[-1]*20.,
             optimum_pose=best,algorithm="deterministic local epigraph on exact single contact resultant",
             outer_trace=trace)
    return best,cov


def optimize_partial(des,sc,feet,law,neutral,x0,ledger,label,maxiter):
    # Planar vertical loads with four normal force moments. This predictor
    # generates a posture only; pressure, full traction and the force minimum
    # are solved independently in the LP at the returned posture.
    x0=np.asarray(x0)
    st=pose(des,sc,feet,x0,law,neutral)
    @lru_cache(maxsize=130)
    def data(x):
        s=pose(des,sc,feet,x,law,neutral)
        return s

    def constraints(z):
        st=data(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        if st is None:
            return np.full(9+8+16,-40.)
        cg,grav,foot,_,_=load_setup(st)
        fr=np.array([z[6],1.-z[6]])
        q=z[7:].reshape(2,2)*.1
        total=15.*G
        fx=np.zeros((2,3)); fx[:,2]=fr*total
        weighted0=st["stance"]*fr[:,None]; weighted0[:,2]=0.
        weighted0[:,:2]+=q
        # The total CoP equals COM projection. Leave the y/x force moments
        # independent on each sole and add them to the moment about E.
        moment=np.cross(weighted0-fr[:,None]*st["E"],[0.,0.,total])
        tau,_,_=map_components(st,fx,moment,grav,foot)
        return np.r_[geometry_values(st),(q-fr[:,None]*FOOT_LIMITS[0]).ravel()/.02,
                    (fr[:,None]*FOOT_LIMITS[1]-q).ravel()/.02,
                    (CAP-tau.ravel())/2.,(CAP+tau.ravel())/2.]

    def equilibrium(z):
        st=data(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        if st is None:return np.array([4.,4.])
        fr=np.array([z[6],1.-z[6]])
        cp=fr@st["stance"][:,:2]+z[7:].reshape(2,2).sum(axis=0)*.1
        return (cp-st["st"]["cg"][:2])/.1

    x=np.r_[(x0-BODY_ORIGIN)/COORD_SCALE,.23,-.05,.01,-.13,.02]
    bounds=np.vstack(((BOUNDS-BODY_ORIGIN[:,None])/COORD_SCALE[:,None],[0.,1.],np.tile([-1.5,1.5],(4,1))))
    fit=ledger.run("SLSQP_vertical_resultant","partial/"+label,minimize,lambda z:z[6],x,method="SLSQP",
               bounds=bounds,constraints=({"type":"ineq","fun":constraints},{"type":"eq","fun":equilibrium}),
               options={"maxiter":maxiter,"ftol":1e-10,"eps":1e-7})
    return fit.x[:6]*COORD_SCALE+BODY_ORIGIN,dict(partial_optimizer_status=int(fit.status),
              partial_optimizer_message=fit.message,partial_iterations=fit.nit,partial_evals=fit.nfev,
              partial_min_constraint=float(constraints(fit.x).min()),
              partial_equilibrium_max=float(max(abs(equilibrium(fit.x)))),
              predicted_left_N=fit.x[6]*15.*G)


def solve_family(name,jobs,ledger,output,allow_partial):
    des,sc,feet=case(name)
    law,neutral=d.setup()
    result=[]
    for job in jobs:
        key=job["key"]
        init=np.asarray(job["pose"])
        anchors=feet.copy()
        lift=job.get("left_sole_clearance_m",0.)
        anchors[0,2]+=lift
        kw=dict(airborne_left=lift>0.)
        sol,coverage=optimize_single(des,sc,anchors,law,neutral,init,ledger,key)
        trial=[]
        for role,p in (("seed",init),("optimized_zero",sol)):
            a=frame(ledger,f"{key}/{role}/without_continuous_cap",des,sc,anchors,p,law,neutral,cap=100.,
                    zero=True,certificate=(role=="optimized_zero"),**kw)
            a.update(role=role)
            trial.append(a)
            if a.get("accepted") and a["peak_Nm"]<=CAP+1e-7:
                a2=frame(ledger,f"{key}/{role}/continuous_cap",des,sc,anchors,p,law,neutral,
                         zero=True,certificate=True,**kw)
                a["exact_at_11p16"]=a2
        if not lift:
            for role,p in (("seed",init),("optimized_zero",sol)):
                q=frame(ledger,f"{key}/{role}/min_left_at_cap",des,sc,anchors,p,law,neutral,
                        objective="left")
                q["role"]=role+"/minimum_left"
                trial.append(q)
        record=dict(case_id=name,start=job,coverage=coverage,trials=trial)
        emit(output,record);result.append(record)
        print(name,key,coverage["iterations"],[ (t["role"],t["status"],
                None if not t.get("accepted") else tuple(np.round([t["peak_Nm"],t["foot_load_N"][0][2]],5)))
                for t in trial],flush=True)

    full=any(t.get("exact_at_11p16",{}).get("accepted") and
             not record["start"].get("left_sole_clearance_m",0.)
             for record in result for t in record["trials"])
    if allow_partial and not full:
        for r in result:
            if r["start"].get("left_sole_clearance_m",0.):continue
            key=r["start"]["key"]
            x=r["start"]["pose"]
            remaining=160-r["coverage"]["iterations"]
            if remaining<=0:
                continue
            sol,cov=optimize_partial(des,sc,feet,law,neutral,x,ledger,key,remaining)
            a=frame(ledger,f"{key}/optimized_min_left_at_cap",des,sc,feet,sol,law,neutral,objective="left",certificate=True)
            a["role"]="optimized_min_left_at_cap"
            a["partial_search"]=cov
            emit(output,dict(case_id=name,start=r["start"],coverage=cov,trials=[a]))
            print(name,key,"partial",a["status"],None if not a.get("accepted") else a["foot_load_N"][0][2],flush=True)


def main():
    arg=argparse.ArgumentParser();arg.add_argument("case",choices=("primary","track"))
    sel=arg.parse_args().case
    reg=n.read_json(HERE/"执行登记与输入指纹.json")
    if sel=="primary":
        jobs=reg["starts"];name=IDS[0];file="C021端点逐案.jsonl"; l=Ledger("endpoint","限定初值")
    else:
        jobs=[dict(key="T"+str(i),source="C022 archive or C021 frozen representative placement",pose=x)
              for i,x in enumerate(reg["track_starts"])]
        name=IDS[1];file="C022端点逐案.jsonl";l=Ledger("track","轨距对照")
    with n.free_roll_model():
        solve_family(name,jobs,l,file,allow_partial=True)
    print("solver calls",l.count,flush=True)


if __name__=="__main__":
    main()

