"""Independent necessary single-foot wrench checks on the chosen terminal poses."""
from r62a_common import *

def main():
    records=[]
    with free_roll_model():
        laws,neutral=d.setup()
        book=sources()
        for row in load(HERE/"R62A_临界帧单项归因.json"):
            case=book[row["case_id"]]
            design,sc,feet=from_case(case)
            topo=row["topology"]
            st=pose_state(design,sc,feet,row["body_pose"],topo,laws,neutral)
            torques,axes,cop_margin=d.static_single_values(st)
            cm=st["st"]["cg"]
            right=st["stance"][1]
            y_range=st["stance"][:,1]
            support_gap=max(0.,right[1]-.045-cm[1])
            records.append(dict(case_id=case["id"],topology=topo,path_id=row["path_id"],step=row["step"],
                forced_single_foot_peak_Nm=float(max(abs(torques))),
                excess_over_continuous_Nm=max(0.,float(max(abs(torques)))-11.16),required_motor_Nm=torques,
                necessary_passive_axis_residual_Nm=axes,max_absolute_axis_residual_Nm=float(max(abs(axes).ravel())),
                remaining_right_foot_CoP_margin_mm=1000.*cop_margin,
                right_foot_required_cop_local_mm=1000.*(cm-right)[:2],
                geometric_left_load_lower_bound_N=TOTAL*support_gap/(y_range[1]-y_range[0]),
                note="Static resultant at fixed posture and zero left load; pressure-grid capacity separately checked by LP."))
    dump("R62A_零载必要力扳手.json",records)
    table("R62A_零载必要力扳手.csv",records)
    print([(x["case_id"],x["topology"],round(x["forced_single_foot_peak_Nm"],3),
            round(x["max_absolute_axis_residual_Nm"],3),round(x["remaining_right_foot_CoP_margin_mm"],3))
           for x in records],flush=True)

if __name__=="__main__":
    main()