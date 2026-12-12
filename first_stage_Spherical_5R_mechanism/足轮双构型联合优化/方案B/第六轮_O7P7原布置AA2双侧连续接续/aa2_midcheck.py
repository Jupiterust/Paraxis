"""Fresh alternate-basis pressure solve at each originally inserted middle node."""
from aa2_review import *


def main():
    cfg,bd=u.setup();wt=e.spec()
    B=read("B_双侧选定路径及17点验收.json")
    C=read("C_双侧加密与短段验收.json")
    log=Budget("C","逐中点独立压力复配")
    rows=[]
    for side in SIDES:
        path=dense_source(side,B,C)
        primary=path["dense"]["knots"]
        for row in primary[1::2]:
            if not row["accepted"]:
                continue
            f=fframe(side,row["pose"],"C33",row["node"],0.,False,row["s"],row["path_id"])
            ref=np.asarray(row["ground_grid_N"])
            options=[]
            for mode in ("highs-ds","highs-ipm"):
                r=check(log,cfg,bd,wt,f,f"{side}/{row['node']}/fresh midpoint {mode}",ref=ref,method=mode)
                options.append(r)
                if r["accepted"]:
                    break
            fdelta=abs(np.asarray(r["ground_grid_N"])-ref).max() if r["accepted"] else None
            tdelta=abs(np.asarray(r["net_legs_Nm"])-row["net_legs_Nm"]).max() if r["accepted"] else None
            loadedelta=abs(np.asarray(r["foot_load_N"])-row["foot_load_N"]).max() if r["accepted"] else None
            rows.append(dict(side=side,node=row["node"],s=row["s"],accepted=r["accepted"],
                       peak_cell_delta_N=fdelta,peak_leg_delta_Nm=tdelta,peak_foot_resultant_delta_N=loadedelta,
                       attempts=options))
        print("odd independent",side,sum(x["accepted"] for x in rows if x["side"]==side),flush=True)
    write("C_32个新增中点独立配载.json",rows)


if __name__=="__main__":
    with n.free_roll_model():
        main()

