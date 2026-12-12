"""Bounded AA2 endpoints, fresh finite pressure and supplemental surplus load."""
from endpoint_model import *


def label(side,event):
    return side+"/"+event


def accepted_metric(q):
    return q.get("accepted",False)


def run_batch(part,tag,hardware,independent_suffix=None):
    check=read("A_原姿态回归与三层复配.json")
    assert check["passed"]
    reg=read("执行登记与锁定输入.json")
    cfg,bundle=u.setup()
    routes=source()
    log=Ledger(part,tag)
    fresh=Ledger("I",independent_suffix or tag)
    result={}
    f=routes["R"]["B"][0]
    poses=[]
    e0=rc.evaluate(log,cfg,bundle,f,hardware,"actual",label=f"{tag}/shared/E0",
                   reference=np.asarray(f["pressure_grid_N"]))
    e0_i=rc.evaluate(fresh,cfg,bundle,f,hardware,"actual",label=f"{tag}/shared/E0/DS",
                       method="highs-ds")
    result["E0"]=dict(primary=e0,independent=e0_i,passed=e0["accepted"] and e0_i["accepted"])
    for side,event in product(SIDES,EVENTS):
        setup=label(side,event)
        f=event_frame(routes,side,event)
        z=f["lift_m"]
        attempts=[]
        raw=reg["seeds"][setup]
        for item in raw:
            r=reduced(log,cfg,bundle,side,z,hardware,item["pose"],f"{tag}/{setup}/{item['name']}")
            r["seed"]=item["name"]
            emit(f"{tag}_外层逐次搜索.jsonl",dict(event=setup,**r))
            if r["analytic"] is not None:
                attempts.append(r)
            print("opt",tag,setup,r["seed"],r["status"],round(r.get("analytic",{}).get("max_torque",90.),6),
                  round(r["minimum_scaled"],6),flush=True)
        for record in raw:
            data=prepare(cfg,bundle,side,np.asarray(record["pose"]),z,hardware)
            if data is not None:
                attempts.append(dict(seed="held_"+record["name"],pose=record["pose"],analytic=data[2],
                                     minimum_scaled=data[2]["minimum_other_margin"]))
        # Rebuild at the best local points even when their legs cannot meet the cap.
        order=sorted(attempts,key=lambda q:(q["analytic"]["minimum_other_margin"]< -1.e-7,
                                           max(0.,-q["analytic"]["minimum_other_margin"]),
                                           q["analytic"]["max_torque"]))
        checks=[]
        done=[]
        stored=[]
        for j,x0 in enumerate(order):
            a=x0["analytic"]
            if any(max(abs(np.asarray(p)-x0["pose"]))<3.e-7 for p in done):
                continue
            done.append(x0["pose"])
            row=rc.evaluate(log,cfg,bundle,f,hardware,"actual",label=f"{tag}/{setup}/LP/{j}",
                            original_pose=x0["pose"])
            rec=dict(seed=x0["seed"],analytic=a,fit=row)
            checks.append(rec)
            if row["accepted"]:
                stored.append(rec)
            if len(done)>=10:
                break
        independently=[]
        for j,x0 in enumerate(stored[:3]):
            fin=rc.evaluate(fresh,cfg,bundle,f,hardware,"actual",label=f"{tag}/{setup}/selected/DS/{j}",
                       method="highs-ds",original_pose=x0["fit"]["pose"])
            if fin.get("issue")=="LP_4":
                fin=rc.evaluate(fresh,cfg,bundle,f,hardware,"actual",label=f"{tag}/{setup}/retry interior",
                       method="highs-ipm",original_pose=x0["fit"]["pose"],reference=np.asarray(x0["fit"]["ground_grid_N"]))
            a=fin["accepted"] and max(abs(np.asarray(fin["net_legs_Nm"])-x0["fit"]["net_legs_Nm"]))<2.e-6
            independently.append(dict(accepted=bool(a),row=fin,seed=x0["seed"],
                                      analytic=x0["analytic"],main=x0["fit"]))
        chosen=next((p for p in independently if p["accepted"]),None)
        res=dict(event=event,side=side,source_path=f["path_id"],passed=chosen is not None,primary_checks=checks,
                 independent=independently,best=chosen,closest=order[0] if order else None,outer_attempts=len(raw))
        result[setup]=res
        dump(f"{tag}_{side}_{event}_端点见证.json",res)
        print(tag,setup,"pass",res["passed"],"peak",chosen["row"]["peak_Nm"] if chosen else (
              order[0]["analytic"]["max_torque"] if order else None),flush=True)
    dump(f"{tag}_五事件验收.json",result)
    return result


def method_main():
    run_batch("B","B_本地AA2",spec())


if __name__=="__main__":
    with n.free_roll_model():
        method_main()

