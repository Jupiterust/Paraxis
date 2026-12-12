"""Localize failed rows/bounds from the original preserved return only."""
from worker import HERE,ORIGINAL_MATRIX,fp,obj,rows,save,WORK_LOG
import numpy as np


def main():
    v=obj(HERE/"替代C-P_完整正载验收.json")
    y=obj(HERE/"替代C-P_补正向量与误差.json")
    history=rows(WORK_LOG)
    assert sum(r["event"]=="reserve" for r in history)==sum(r["event"]=="arithmetic_reserve" for r in history)==1
    assert not v["passed"] and not v["right_load_proved_positive"]
    source=HERE/"替代C-P_原矩阵逐项误差.npz"
    assert fp(source)["sha256"]==v["detailed_error_audit_sha256"]
    assert fp(ORIGINAL_MATRIX)["sha256"]==v["original_work_matrix_sha256"]
    with np.load(source,allow_pickle=False) as a:
        below=a["work_lower_guarded_slack"]
        above=a["work_upper_guarded_slack"]
        guard=a["work_bound_guard"]
        row=a["work_row_guarded_excess"]
    with np.load(ORIGINAL_MATRIX,allow_pickle=False) as b:
        hi=b["upper"]
        area=b["area"]
        side=b["side"]
    tol=1.e-7
    high_ids=np.flatnonzero(above< -tol)
    assert np.all(below>= -tol) and np.all(row<=tol)
    corrected=y["full_4321"]
    failed=[]
    for j in high_ids:
        cell,axis=divmod(int(j),3)
        assert side[cell]==0 and axis==2 and j in y["correction"]["columns"]
        failed.append(dict(column_0=int(j),left_grid_0=cell,work_upper_N=hi[j],
            corrected_nominal_N=corrected[j],uncertainty_guard_N=guard[j],
            conservative_work_overrun_N=-above[j],signed_tol_N=tol,
            conservative_physical_pressure_margin_N=80000*area[cell]-corrected[j]-guard[j]))
    assert len(failed)==2 and all(x["conservative_physical_pressure_margin_N"]>0. for x in failed)
    save("替代C-P_工作上界超限定位.json",dict(physical_key=v["physical_key"],id=v["id"],
         upper_bound_excesses=failed,other_rows_with_excess=0,lower_bound_excesses=0,
         diagnosis_only=True,solution_unchanged=True,new_LP=0,new_correction=0))


if __name__=="__main__":
    main()