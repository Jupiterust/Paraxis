"""Recheck individual diagnostics at a finite, jointly admissible posture."""
from grid_diag import *


def run():
    key=read("代表点及诊断初值登记.json")["lead"]
    cfg=config_map()[key]
    selected=[q for q in lines("代表点诊断逐案.jsonl") if q.get("id")==key and q.get("condition")=="joint21"
              and q["stage"]=="reselected" and q["result"]["accepted"]]
    ledger=Ledger("diag","联合可行姿态的单因素复配")
    trials=[]
    with n.free_roll_model(),ledger.at(key):
        setup=c.case_setup(cfg)
        for row in selected:
            for cond in ("pressure80","active49"):
                event=row["event"];side=row["side"]
                if ledger.count>=ledger.limit:break
                result=check(ledger,f"{key}/{cond}/{event}/{side}/reuse_joint_pose",setup,cfg,cond,event,side,
                               row["pose"],row["raise_m"])
                trials.append(dict(id=key,side=side,event=event,condition=cond,limits=MODES[cond],pose=row["pose"],
                 source="verified joint21 pose, relax other diagnostic limits only",stage="joint_pose_single_factor",
                 raise_m=row["raise_m"],result=result))
    store("联合姿态的单因素复配.json",trials)
    print("joint-pose diagnostics",ledger.count,sum(x["result"]["accepted"] for x in trials),flush=True)


if __name__=="__main__":run()

