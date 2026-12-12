"""Test up to two previously registered concepts with immutable hardware parameters."""
from functools import lru_cache
from scipy.optimize import least_squares
from top_model import *
from top_fixed import get_path,named_states,air_equilibrium


def join(matrices,times,ledger,label):
    both=m.independent(matrices)
    offsets=np.r_[0,np.cumsum([len(q["bounds"]) for q in matrices])]
    ri=[]; co=[]; values=[]; rhs=[]
    for i,(a,b) in enumerate(zip(matrices,matrices[1:])):
        x=np.vstack((a["force"].reshape(18,-1),a["bands"].reshape(4,-1)))
        y=np.vstack((b["force"].reshape(18,-1),b["bands"].reshape(4,-1)))
        for u,v in zip(x,y):
            jj=np.flatnonzero(u); kk=np.flatnonzero(v)
            if not (len(jj) or len(kk)):continue
            for s in (-1.,1.):
                ri.extend([len(rhs)]*(len(jj)+len(kk)))
                co.extend(list(offsets[i]+jj)+list(offsets[i+1]+kk))
                values.extend(list(s*u[jj])+list(-s*v[kk]))
                rhs.append(220.*(times[i+1]-times[i]))
    M=sparse.csr_matrix((values,(ri,co)),shape=(len(rhs),offsets[-1]))
    both["ub"]=sparse.vstack((both["ub"],M),format="csr")
    both["u"]=np.r_[both["u"],rhs]
    both["obj"]=np.zeros(offsets[-1])
    both["obj"][offsets[-2]:]=matrices[-1]["force"][0,0,2]
    fit=ledger.lp(label,both,seconds=18.)
    seq=[]
    if fit.success:
        for i,s in enumerate(matrices):
            from types import SimpleNamespace
            seq.append(n.metrics(s,SimpleNamespace(success=True,x=fit.x[offsets[i]:offsets[i+1]])))
    return int(fit.status),seq


def moment_match(st,v,param,lhome,left):
    q,up,parts=element_metrics(st,v,param,lhome)
    prepared,desc=mass_model(st,v,15.,"body_only")
    body=prepared["st"]
    g=n.gravity_axis(st,.18)
    brackets=bracket_point(st,v)
    g+=np.einsum("lij,lij->li",st["axes"],np.cross(brackets[:,None,:]-st["base"],
                                                  [0.,0.,-9.81*v.part_masses_kg[1]]))
    total=np.array([left,1.-left])*TOTAL
    found=[]
    penalties=[]
    for j in range(2):
        origin=st["stance"][j].copy()
        origin[2]=0.
        F=np.array([0.,0.,total[j]])
        A=st["axes"][j,:2]
        moment=np.einsum("ij,ij->i",A,np.cross(origin-st["base"][j,:2],F))
        xy=np.linalg.solve(-A@m.cross_matrix([0.,0.,1.])[:,:2], -(g[j,:2]+q[j,:2]+moment))
        found.append(total[j]*origin[:2]+xy)
        xybox=np.array([[-.145,-.045],[.025,.045]])*total[j]
        penalties.extend(np.maximum(xybox[0]-xy,0.))
        penalties.extend(np.maximum(xy-xybox[1],0.))
    err=(sum(found)-TOTAL*body["cg"][:2])/TOTAL
    return err,np.asarray(penalties)


def predictor(raw,rec,v,ds,sc,feet,law,n0,k,home,budget,label,goal,nfev=9):
    @lru_cache(512)
    def query(x):
        return n.pose_state(ds,sc,feet,x,v.topology,law,n0)
    scale=np.array([.16,.2,.38,.22,.16,.14,1.])
    base=np.r_[np.zeros(5),.8,0.]
    mu=np.linspace(.5,.13,17)
    seed=np.c_[raw,mu]
    low=np.array([-.28,-.35,-.52,-.26,-.12,.64,0.])
    high=np.array([.30,.35,.52,.26,.12,.86,1.])
    seed=np.clip(seed,low,high)
    def errors(z):
        seq=np.vstack((seed[0],z.reshape(16,7)*scale+base))
        vals=[]
        for i,r in enumerate(seq[1:],1):
            st=query(tuple(r[:6]))
            if st is None:
                lst=np.ones(27)*20.
            else:
                try:
                    mis,area=moment_match(st,v,k,home,r[6])
                    lst=np.r_[mis*220.,area/1.8,
                        np.maximum(0.,abs(st["motor_deg"])-49.9).ravel()/2.,
                        np.maximum(0.,abs(st["theta_deg"]-90.)-9.9).ravel(),
                        np.maximum(0.,abs(st["angles"][:,:2]).ravel()-[.524,2.0,.524,2.0])*2.,
                        max(0.,st["closure_m"]-5e-5)/.0004]
                except (ValueError,np.linalg.LinAlgError):
                    lst=np.ones(27)*20.
            assert len(lst)==27
            vals.append(np.r_[np.where(np.isfinite(lst),lst,20.),
                              .14*(r-seed[i])/scale,.22*(r-seq[i-1])/scale])
        return np.r_[np.concatenate(vals),3.5*(seq[-1,6]-goal)]
    J=sparse.lil_matrix((16*41+1,16*7),dtype=bool)
    for i in range(16):
        J[i*41:(i+1)*41,max(0,i-1)*7:(i+1)*7]=True
    J[-1,-1]=True
    result=budget.run("path pose/load least_squares",label,least_squares,errors,
                      ((seed[1:]-base)/scale).ravel(),
                      bounds=(np.tile((low-base)/scale,16),np.tile((high-base)/scale,16)),
                      jac_sparsity=J.tocsr(),max_nfev=nfev,ftol=2e-6,gtol=2e-6,xtol=2e-6)
    return np.vstack((seed[0,:6],(result.x.reshape(16,7)*scale+base)[:,:6])),int(result.status)


def verify_positions(positions,times,case,info,ledger,label,laws,neutral):
    v=BYNAME[info["name"]]
    k=np.asarray(info["mechanical_parameters"])
    home=np.asarray(info["distance_reference_m"])
    ds,sc,feet=cam_case(case)
    raw=[]; systems=[]
    for i,(x,t) in enumerate(zip(positions,times)):
        st=n.pose_state(ds,sc,feet,x,v.topology,laws,neutral)
        status=n.strict_geometry(st)
        if status:
            raw.append(dict(step=i,t=t,pose=x,status=status,geometry={} if st is None else n.frame_data(st)))
            break
        check,mat=analyze(st,ds,v,k,home,ledger,f"{v.name}/{label}/{i}",laws,
                          targets=[(0,0,5.),(1,0,5.)] if i==0 else [])
        raw.append(dict(step=i,t=t,pose=x,geometry=n.frame_data(st),**check))
        if check["status"]!=0:break
        systems.append(mat[0])
    if systems:
        j,seq=join(systems,times[:len(systems)],ledger,f"{v.name}/{label}/joint")
        if j==0:
            for r,metrics in zip(raw,seq):
                r["joint"]=metrics
            force=np.asarray(seq[-1]["forces_N"])[0,0]
            residual=max(abs(force))
        else:residual=None
    else:
        j=None;residual=None;seq=[]
    reached=len(systems)==len(times)
    return dict(label=label,hardware=v.name,case=case,pointwise_count=len(systems),
                indexed_full=len(times),joined_count=len(seq),
                last_passed_event="E1" if reached and residual is not None and residual<=1.e-5 else "E0" if seq else None,
                joined_L_terminal_N=seq[-1]["forces_N"][0][0][2] if reached and seq else None,
                joined_L_at_last_prefix_N=seq[-1]["forces_N"][0][0][2] if seq else None,
                zero_pass=bool(reached and residual is not None and residual<=1.e-5),
                joint_status=j,first_failed_frame=None if reached else len(systems),frames=raw)


def select(info):
    outcomes=[]
    for x in info:
        v=BYNAME[x["name"]]
        good=[z for z in x["fixed_samples"] if z["status"]==0]
        level=bool(good and good[0]["stage"]=="level")
        air=sum(r["stable_small_perturbations"] and r["sole_gap_mm"]>=0 for r in x["air_samples"])
        stow=next((r for r in x["wheel_snapshots"] if r["event"]=="W_terminal"),{})
        # Ordering favors evidence then diversity between B and C. Preserve
        # the best C design as a conditional-complexity comparison.
        outcomes.append(dict(name=x["name"],family=x["name"][0],level=level,
                    static_count=len(good),air_count=air,wheel_isolated=stow.get("status")==0,
                    added_mass_kg=2*sum(v.part_masses_kg),
                    fit_slack_Nm=sum(r["slack_Nm"] for r in x["fitted_support"])))
    rank=lambda r:(not r["level"],-r["air_count"],-r["static_count"],r["fit_slack_Nm"],r["added_mass_kg"])
    pick=[]
    for family in ("B","C"):
        winners=sorted([x for x in outcomes if x["family"]==family and x["level"]],key=rank)
        if winners:pick.append(winners[0]["name"])
    if not pick:
        eligible=[z for z in sorted(outcomes,key=rank) if z["level"]]
        pick.extend(r["name"] for r in eligible[:2])
    return outcomes,pick


def main():
    ledger=Ledger("path","十七节点续") if (HERE/"账_path_十七节点.jsonl").exists() else Ledger("path","十七节点")
    info=n.read_json(HERE/"六概念固定筛选.json")
    judges,selected=select(info)
    if not (HERE/"筛选分数与连续试案.json").exists():
        dump("筛选分数与连续试案.json",dict(all_fixed=judges,selected_for_investigation=selected))
    results=n.readl(HERE/"同参数卸载尝试.jsonl")
    done={(r["hardware"],r["label"]) for r in results}
    with free_roll_model():
        laws,neutral=d.setup()
        for name in selected:
            rec=next(x for x in info if x["name"]==name)
            v=BYNAME[name]
            ds,sc,feet=cam_case(CASES[0])
            raw=get_path(CASES[0],v,laws,neutral)
            for label,scale,goal in (("archived_flat_start",1.,None),("adjust_17",1.,0.03),("adjust_17_small",.63,.13)):
                if (name,label) in done:continue
                poses=raw[0]+scale*(raw-raw[0])
                marker=None
                if goal is not None:
                    poses,marker=predictor(poses,rec,v,ds,sc,feet,laws,neutral,
                                      np.asarray(rec["mechanical_parameters"]),np.asarray(rec["distance_reference_m"]),
                                      ledger,f"{name}/{label}/outer",goal)
                out=verify_positions(poses,TIME,CASES[0],rec,ledger,label,laws,neutral)
                out["predictor_status"]=marker
                results.append(out)
                append("同参数卸载尝试.jsonl",out)
                print(name,label,out["pointwise_count"],out["joined_count"],out["joined_L_terminal_N"],flush=True)
    dump("卸载阶段验收.json",results)
    print("path calls",ledger.count,flush=True)


if __name__=="__main__":
    main()