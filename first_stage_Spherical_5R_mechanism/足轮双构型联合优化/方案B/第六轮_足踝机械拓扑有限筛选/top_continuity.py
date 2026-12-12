"""Independent load-continuity witness via causal allocation on fixed sampled paths."""
import argparse
from top_model import *


def sequence(poses,times,rec,ledger,key,law,neutral):
    v=BYNAME[rec["name"]]; p=np.asarray(rec["mechanical_parameters"])
    home=np.asarray(rec["distance_reference_m"])
    ds,sc,feet=cam_case(CASES[0]); prev=None; result=[]
    for i,(pose,t) in enumerate(zip(poses,times)):
        st=n.pose_state(ds,sc,feet,pose,v.topology,law,neutral)
        reason=n.strict_geometry(st)
        row=dict(step=i,t=float(t),pose=pose)
        if reason:
            result.append(dict(row,status=reason,geometry={} if st is None else n.frame_data(st)))
            break
        sys,body,md=pressure_system(st,ds,v,law,("E","E"),[(0,0,5.),(1,0,5.)] if i==0 else [])
        if sys is None:
            result.append(dict(row,status="contact_geometry"));break
        bound,Q,R,parts,active=bind_ankle(sys,body,v,p,home)
        maps=np.vstack((bound["force"].reshape(18,-1),bound["bands"].reshape(4,-1)))
        if prev is not None:
            ramp=220.*(t-times[i-1])
            bound=dict(bound,ub=sparse.vstack([bound["ub"],sparse.csr_matrix(maps),sparse.csr_matrix(-maps)],format="csr"),
                       u=np.r_[bound["u"],prev+ramp,-prev+ramp])
        cost=bound["force"][0,0,2].copy()
        cost[-1]=1.e-5
        fit=ledger.lp(f"{rec['name']}/{key}/{i}/guarded_allocation",bound,cost)
        state=n.metrics(bound,fit)
        if fit.success:
            if state["force_error_N"]>1e-5 or state["moment_error_Nm"]>1e-6 or state["constraint_max_violation"]>1e-7:
                result.append(dict(row,status="constraint_residual",geometry=n.frame_data(st),metrics=state))
                break
            now=maps@fit.x
            state["required_torso_drive_Nm"]=R
            state["ankle_on_shoe_Nm"]=Q
            state["case_mass"]=md
            state["max_adjacent_force_N"]=0. if prev is None else float(abs(now-prev).max())
            prev=now
        result.append(dict(row,geometry=n.frame_data(st),**state))
        if not fit.success: break
    prefix=[r for r in result if r["status"]==0]
    last=np.asarray(prefix[-1]["forces_N"])[0,0] if prefix else None
    return dict(hardware=rec["name"],label=key,zero_pass=bool(len(prefix)==len(poses) and max(abs(last))<=1e-5),
                planned_nodes=len(poses),joined_nodes=len(prefix),
                last_L_N=float(last[2]) if last is not None else None,
                last_joined_step=len(prefix)-1 if prefix else None,
                terminal_left_N=float(last[2]) if last is not None and len(prefix)==len(poses) else None,
                failed_status=result[-1]["status"] if len(prefix)!=len(poses) else None,
                method="sequential LP with hard neighbor reaction constraints, a valid if conservative joint witness",
                frames=result)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--dense",action="store_true")
    dense=parser.parse_args().dense
    ledger=Ledger("verify" if dense else "path","负载交接")
    fixed={x["name"]:x for x in n.read_json(HERE/"六概念固定筛选.json")}
    evidence=n.read_json(HERE/"卸载阶段验收.json") if not dense else n.read_json(HERE/"十七节点连续配载复验.json")
    filename="三十三节点连续配载复验.json" if dense else "十七节点连续配载复验.json"
    results=[]
    with free_roll_model():
        law,neutral=d.setup()
        for name in dict.fromkeys(q["hardware"] for q in evidence):
            candidates=[r for r in evidence if r["hardware"]==name]
            if dense:
                best=max(candidates,key=lambda r:(r["joined_nodes"],-(r["last_L_N"] if r["last_L_N"] is not None else 1e3)))
                prefix=best["joined_nodes"]
                source=best["frames"][:prefix]
                if prefix<2:continue
                p=np.asarray([r["pose"] for r in source]); t=np.asarray([r["t"] for r in source])
                t2=np.linspace(0,t[-1],2*len(t)-1)
                poses=[(np.array([np.interp(t2,t,p[:,i]) for i in range(6)]).T,t2,"dense_"+best["label"])]
            else:
                best=max(candidates,key=lambda r:r["pointwise_count"])
                raw=np.array([r["pose"] for r in best["frames"]])
                cases=[(raw,"same_nodes")]
                if len(raw)==17:
                    cases.append((raw[0]+.75*(raw-raw[0]),"contract_0p75"))
                poses=[(p,TIME[:len(p)],best["label"]+"_"+k) for p,k in cases]
            for p,t,k in poses:
                result=sequence(p,t,fixed[name],ledger,k,law,neutral)
                result["full_E0_to_E1_horizon"]=len(p)==(33 if dense else 17)
                if not result["full_E0_to_E1_horizon"]:result["zero_pass"]=False
                results.append(result)
                print(name,k,result["joined_nodes"],result["last_L_N"],result["failed_status"],flush=True)
    dump(filename,results)
    print(ledger.package,ledger.count,flush=True)


if __name__=="__main__":
    main()