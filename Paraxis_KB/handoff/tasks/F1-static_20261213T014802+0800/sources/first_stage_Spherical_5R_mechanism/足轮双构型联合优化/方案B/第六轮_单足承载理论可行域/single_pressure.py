"""Analytic support envelope of the finite foot pressure grid and endpoint refinement."""
import argparse
from scipy.optimize import minimize

from single_endpoint import *


def pressure_support():
    pts,area=m.mask_grid("original",True)
    cells=pts[:,:2]
    assert np.max(abs(area-area[0]))<1e-14
    cap=float(area[0]*1e5)
    # A support-order change occurs only at a direction perpendicular to a
    # pair of grid-cell centers. Between consecutive directions the order is
    # fixed, so the support bound is linear in the normal.
    angles=np.array([np.arctan2(x,-y) for x in range(36) for y in range(-19,20)
                     if x>0 or y>0])
    angles=np.unique(np.round(np.r_[angles,angles+np.pi]%(2*np.pi),12))
    normals=np.c_[np.cos(angles),np.sin(angles)]
    projections=np.sort(normals@cells.T,axis=1)[:,::-1]
    sums=np.c_[np.zeros(len(angles)),np.cumsum(projections*cap,axis=1)]
    return normals,projections,sums,cap


NORM, VAL, SUM, CELL_CAP=pressure_support()


def support_value(normal_N):
    normal_N=np.clip(normal_N,0.,VAL.shape[1]*CELL_CAP-1e-9)
    n=int(np.floor(normal_N/CELL_CAP))
    return SUM[:,n]+VAL[:,n]*(normal_N-n*CELL_CAP)


def reduced_hull(total, method):
    return support_value(total*G)/(total*G)


def refine_single(des,sc,feet,law,neutral,x0,ledger,label,maxiter,total=15.,method="body_only"):
    support=reduced_hull(total,method)
    @lru_cache(maxsize=96)
    def evaluate(x):
        s=pose(des,sc,feet,x,law,neutral)
        if s is None:
            return np.full(8,90.),np.full(4,-1.),np.full(9,-40.),np.full(len(NORM),-1.)
        torque,margin=analytic_single(s,total,method)
        cg,*_=load_setup(s,total,method)
        local=((np.r_[cg[:2],0.]-s["stance"][1])@s["orientation"][1])[:2]
        return torque,margin,geometry_values(s),support-NORM@local

    def constraints(z):
        t,c,g,cp=evaluate(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        return np.r_[g,c/.025,(cp-2e-8)/.025,z[-1]-t/20.,z[-1]+t/20.]

    trace=[]
    def callback(z):
        trace.append(dict(iteration=len(trace)+1,pose=z[:6]*COORD_SCALE+BODY_ORIGIN,peak_Nm=z[-1]*20.,
                         min_scaled_constraint=float(constraints(z).min())))
    bounds=np.vstack(((BOUNDS-BODY_ORIGIN[:,None])/COORD_SCALE[:,None],[0.,5.]))
    x=np.r_[(np.asarray(x0)-BODY_ORIGIN)/COORD_SCALE,max(abs(evaluate(tuple(x0))[0]))/20.+.02]
    x=np.clip(x,bounds[:,0],bounds[:,1])
    fit=ledger.run("SLSQP_exact_pressure_support",label,minimize,lambda z:z[-1],x,method="SLSQP",
                   bounds=bounds,constraints={"type":"ineq","fun":constraints},callback=callback,
                   options={"maxiter":maxiter,"ftol":2e-11,"eps":1e-8})
    return fit.x[:6]*COORD_SCALE+BODY_ORIGIN,dict(optimizer_status=int(fit.status),iterations=int(fit.nit),
            evaluation_count=int(fit.nfev),unique_geometry_trials=evaluate.cache_info().misses,
            min_scaled_constraint=float(constraints(fit.x).min()),epigraph_Nm=float(fit.x[-1]*20.),
            algorithm="single-support normal-force support polytope for original 5 mm cells plus signed active epigraph",
            optimizer_message=fit.message,outer_trace=trace)


def refine_partial(des,sc,feet,law,neutral,x0,ledger,label,maxiter):
    @lru_cache(maxsize=100)
    def model(key):
        return pose(des,sc,feet,key,law,neutral)

    def constraints(z):
        s=model(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        k=9+8+16+2*len(NORM)
        if s is None:
            return np.full(k,-20.)
        cg,b,foot,_,_=load_setup(s)
        f=z[6]
        weights=np.array([f,1.-f])
        total=15.*G
        moments=z[7:].reshape(2,2)*.1
        world_xy=s["stance"][:,:2]*weights[:,None]+moments
        base=np.c_[world_xy,np.zeros(2)]-weights[:,None]*s["E"]
        vertical=np.c_[np.zeros((2,2)),total*weights]
        tau,_,_=map_components(s,vertical,np.cross(base,[0.,0.,total]),b,foot)
        support=np.r_[(support_value(weights[0]*total)-total*NORM@moments[0]),
                      (support_value(weights[1]*total)-total*NORM@moments[1])]
        return np.r_[geometry_values(s),(moments-weights[:,None]*FOOT_LIMITS[0]).ravel()/.02,
                    (weights[:,None]*FOOT_LIMITS[1]-moments).ravel()/.02,
                    (CAP-tau.ravel())/2.,(CAP+tau.ravel())/2.,support/3.]

    def eq(z):
        s=model(tuple(z[:6]*COORD_SCALE+BODY_ORIGIN))
        if s is None:
            return np.full(2,20.)
        weights=np.array([z[6],1.-z[6]])
        resultant=weights@s["stance"][:,:2]+z[7:].reshape((2,2)).sum(axis=0)*.1
        return (resultant-s["st"]["cg"][:2])/.1

    bounds=np.vstack(((BOUNDS-BODY_ORIGIN[:,None])/COORD_SCALE[:,None],[0.,1.],np.tile([-1.5,1.5],(4,1))))
    x=np.r_[(np.asarray(x0)-BODY_ORIGIN)/COORD_SCALE,.14,-.07,.025,-1.19,.02]
    x=np.clip(x,bounds[:,0],bounds[:,1])
    fit=ledger.run("SLSQP_pressure_limited_vertical_predictor",label,minimize,lambda z:z[6],x,
                   method="SLSQP",bounds=bounds,constraints=({"type":"ineq","fun":constraints},{"type":"eq","fun":eq}),
                   options={"maxiter":maxiter,"ftol":1e-10,"eps":1e-8})
    return fit.x[:6]*COORD_SCALE+BODY_ORIGIN,dict(optimizer_status=int(fit.status),iterations=int(fit.nit),
               evaluation_count=int(fit.nfev),predicted_left_N=float(fit.x[6]*15.*G),
               min_scaled_constraint=float(constraints(fit.x).min()),eq_residual=max(abs(eq(fit.x))),
               reason=fit.message)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("kind",choices=("primary","track"))
    sel=ap.parse_args().kind
    name=IDS[0] if sel=="primary" else IDS[1]
    logger=Ledger("endpoint" if sel=="primary" else "track", "有限压力支撑界")
    source=HERE/("C021端点逐案.jsonl" if sel=="primary" else "C022端点逐案.jsonl")
    output="C021有限压力端点.jsonl" if sel=="primary" else "C022有限压力端点.jsonl"
    prior=n.readl(source)
    keys=list(dict.fromkeys(r["start"]["key"] for r in prior))
    des,sc,feet=case(name)
    with n.free_roll_model():
        law,neutral=d.setup()
        cache=[]
        for key in keys:
            rs=[r for r in prior if r["start"]["key"]==key]
            first,*other=rs
            earlier=first["coverage"]["iterations"]+sum(r["coverage"].get("partial_iterations",0) for r in other)
            room=160-earlier
            job=first["start"]
            anchors=feet.copy()
            lift=job.get("left_sole_clearance_m",0.)
            anchors[0,2]+=lift
            if room<2:
                emit(output,dict(case_id=name,start=job,coverage=dict(earlier_iterations=earlier,skipped="160 iterations on this start"),
                                 trials=[]))
                continue
            x0=first["coverage"]["optimum_pose"]
            x,cov=refine_single(des,sc,anchors,law,neutral,x0,logger,key,max(1,min(room,80)))
            sol=frame(logger,key+"/pressure_refined_zero",des,sc,anchors,x,law,neutral,cap=100.,zero=True,
                      airborne_left=lift>0.,certificate=True)
            sol["role"]="pressure_refined_zero"
            if sol.get("accepted") and sol["peak_Nm"]<=CAP+1e-7:
                sol["exact_at_11p16"]=frame(logger,key+"/pressure_refined_zero_at_cap",des,sc,anchors,x,law,neutral,
                             zero=True,airborne_left=lift>0.,certificate=True)
            if lift:
                trial=[sol]
            else:
                ret=frame(logger,key+"/refined_zero_pose_min_left",des,sc,feet,x,law,neutral,objective="left",certificate=True)
                ret["role"]="refined_zero_pose_min_left"
                trial=[sol,ret]
            emit(output,dict(case_id=name,start=job,coverage=dict(earlier_iterations=earlier,**cov),trials=trial))
            print(name,key,"pressure",cov["iterations"],[(x["status"],x.get("peak_Nm"),
                   np.asarray(x.get("foot_load_N",[[None,None,None]]))[0,2]) for x in trial],flush=True)
            if not lift and not sol.get("exact_at_11p16",{}).get("accepted") and room-cov["iterations"]>=5:
                cache.append((job,x,room-cov["iterations"]))
        for job,x,room in cache[:3]:
            key=job["key"]
            pr,cov=refine_partial(des,sc,feet,law,neutral,x,logger,key+"/finite_area_partial",min(room,65))
            ret=frame(logger,key+"/finite_area_partial_exact_LP",des,sc,feet,pr,law,neutral,objective="left",certificate=True)
            ret["role"]="finite_area_partial_exact"
            emit(output,dict(case_id=name,start=job,coverage=cov,trials=[ret]))
            print(name,key,"pressure_partial",cov["iterations"],ret["status"],ret.get("foot_load_N"),flush=True)
    print("calls",logger.count,flush=True)

if __name__=="__main__":
    main()

