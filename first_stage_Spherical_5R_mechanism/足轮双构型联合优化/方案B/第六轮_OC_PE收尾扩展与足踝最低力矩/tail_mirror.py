"""Check signed ankle and actuator mapping for the same mirrored posture."""
from tail_core import *


def run():
    a=read("左右四工况独立压力虚功复核.json")+read("临界容量与正腿矩裕量复核.json")
    r=Ledger("verify","八组镜像同构型复配",basis="highs-ipm")
    out=[]
    with n.free_roll_model():
        for id,cfg in configs().items():
            setup=c.case_setup(cfg)
            with r.at(id):
                for e in EV:
                    base=min((q for q in a if q["id"]==id and q["event"]==e and q["kind"]=="main" and q["passed"]),
                             key=lambda z:z["fit"]["pitch_capacity_Nm"])
                    anti="R" if base["side"]=="L" else "L"
                    pos=x.flip(base["pose"],"L")
                    q=pressure(r,cfg,setup,e,anti,pos,f"{id}/{e}/{anti}/same_mirror")
                    p=base["fit"];d0=None;d1=None;d2=None
                    if q["accepted"]:
                        d0=np.asarray(p["torques_Nm"])[c.MOTOR_PERM]-q["torques_Nm"]
                        d1=np.asarray(p["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[::-1]*[-1.,1.,-1.]-q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]
                        d2=np.asarray(p["foot_load_N"])[::-1]@c.MIRROR-q["foot_load_N"]
                    ok=bool(q["accepted"] and max(abs(d0).max(),abs(d1).max(),abs(d2).max())<1e-5)
                    out.append(dict(id=id,event=e,original_side=base["side"],passed=ok,tau_motor_diff_Nm=d0,
                                    ankle_signed_diff_Nm=d1,contact_force_diff_N=d2,reflected=q))
    dump("八组镜像有符号轴矩与接触残差.json",out)
    print("mirrored",r.count,[(z["id"],z["event"],z["passed"]) for z in out],flush=True)

if __name__=="__main__":run()

