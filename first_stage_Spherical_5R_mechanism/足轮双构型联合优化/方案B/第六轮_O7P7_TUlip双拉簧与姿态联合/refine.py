"""Use the last ten physical-pose evaluations per seed; append the ledger."""
import sys
sys.dont_write_bytecode = True

from collections import Counter
from joint_study import *
from scipy.spatial.transform import Rotation as R

def refine(old, hp, study):
    data=O/"G2_初筛姿态.jsonl"
    original=[json.loads(s) for s in data.read_text(encoding="utf8").splitlines()]
    tally=j(O/"G2_初筛计数.json")
    assert sum(x["calls"] for x in tally["groups"].values())==6
    seen={key(np.array(r["body"]),r["physical_support"]) for r in original}
    reps=j(O/"G1_挂点与参数.json")["representatives"]
    limitations={}
    for source in "LR":
        local_keys={key(np.array(r["body"]),r["physical_support"]) for r in original if r["group"]==source}
        assert len(local_keys)==118
        seed=np.array(j(jm/f"D_C-{source}-balanced-2_路径与节点.json")["proof"]["rows"][64]["pose"])
        sign=1. if source=="L" else -1.
        # The first batch found different |q| ordering at the 21 mm lateral
        # probe. Resolve the transition back toward the admissible seed and
        # test whether height/roll can recover the lost leg torque margin.
        trials=np.array([[0,4,0,0,0,0],[0,6,0,0,0,0],[0,16,2,0,0,0],
                         [0,20,3,0,0,0],[0,19,1,-.40,0,0]],dtype=float)
        trials[:,1]*=sign; trials[:,3]*=sign
        trials[:,:3]/=1000; trials[:,3:]=np.deg2rad(trials[:,3:])
        add(book,dict(stage="initial",group=source,type="三类共用",kind="横移次序与力矩余量细查",budget_delta=1))
        for change in trials:
            body=pose(seed,change)
            for side,x in ((source,body),("R" if source=="L" else "L",body*old.m.BODY)):
                k=key(x,side)
                assert k not in local_keys and len(local_keys)<128
                r=prepare(old,hp,study,x,side)
                rec=dict(group=source,type="三类共用",physical_support=side,body=x,delta_world_rotvec_and_xyz=change,
                         repeated_local=False,repeated_global=k in seen,**r)
                if r["stop"] is None:
                    rec["known_margins_pass"]=margins(r)>=-1e-7
                    rec["all_reference_Q_Nm"]={name:[spring(v,p)["Q_Nm"] for v in r["q_rad"]] for name,p in reps}
                add(data,rec); original.append(json.loads(json.dumps(rec,default=clean)))
                local_keys.add(k);seen.add(k)
        count=tally["groups"][source]
        count.update(calls=4,new_poses=len(local_keys),formula_pose_calls=len(local_keys),adaptive_batches=1)
        add(O/"专项返回.jsonl",dict(stage="initial",group=source,type="三类共用",status="完成局部细查",
                                     unique_physical_so_far=len(local_keys),solver_inner_iterations=0))
        unique=[r for r in original if r["group"]==source and not r["repeated_local"]]
        passes=[r for r in unique if r.get("known_margins_pass")]
        needs=[r for r in unique if r["stop"] is None and r["roll_one_sided_lower_gap_Nm"]<=2e-7]
        count["closed_loop_stopping_reasons"]=dict(Counter(str(r["stop"]) for r in unique))
        count["known_non_roll_margins_pass"]=len(passes)
        limits=min(passes,key=lambda r:r["roll_one_sided_lower_gap_Nm"])
        limitations[source]=dict(best=limits,eligible_after_roll_necessary_bound=sum(r["roll_one_sided_lower_gap_Nm"]<=2e-7 for r in passes),
            best_leg_margin_from_uncertified_order=max((r["leg_margin_Nm"] for r in needs),default=None))
    tally.update(global_unique=len(seen),record_rows=len(original),summaries=limitations)
    dump("G2_初筛计数.json",tally)
    print(json.dumps({g:dict(count=tally["groups"][g],best_gap=d["best"]["roll_one_sided_lower_gap_Nm"],
        pass_roll=d["eligible_after_roll_necessary_bound"],other_order_best_leg=d["best_leg_margin_from_uncertified_order"])
        for g,d in limitations.items()},ensure_ascii=True))

def main():
    for method in ("linprog","minimize","least_squares","root","root_scalar","differential_evolution","milp","fsolve","brentq","bisect"):
        setattr(opt,method,block)
    sys.path.insert(0,str(frozen))
    import frozen as F
    old=F.old; hp=old.hp
    remote=old.u.c.d
    el=remote.m.foot.Elastic(0.,0.,0.,0.)
    with patch.object(remote,"setup",return_value=((el,el),np.zeros(2))):
        st=F.source.C.study_from_source()
    with old.n.free_roll_model():
        refine(old,hp,st)
if __name__=="__main__":main()

