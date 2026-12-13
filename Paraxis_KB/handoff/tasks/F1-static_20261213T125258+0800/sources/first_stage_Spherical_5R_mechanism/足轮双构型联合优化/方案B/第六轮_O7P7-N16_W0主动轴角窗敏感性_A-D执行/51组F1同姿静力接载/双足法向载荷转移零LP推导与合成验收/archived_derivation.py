"""Read the archived C-Z vector and C-P row geometry without constructing F1 loads."""
from math import fsum
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from transfer_model import HERE,ROOT,CZ,CP,fp,obj,save,select,checked_manifest,FROWS,ZROWS

REVIEW=ROOT/"分析Agent1_C-P原预留槽迭代停点_独立审核意见_v1.0.md"
CZ_VECTOR=CZ/"C-Z固定三列_补正向量与误差分项.json"
CZ_VERDICT=CZ/"C-Z固定三列_完整格力与承力验收.json"
MATRIX=CP/"C-P_原矩阵与格序.npz"
KEY="A/F1/+16mm/W0/51"


def main():
    marks={}
    marks.update(checked_manifest(CZ,"7215EC686DF5678761608A647CF7D4235F833497CFE70972D779635E06C74739"))
    marks.update(checked_manifest(CP,"527D7FE3F5459F9EC30DA40970C8A637C0C14F366374B386F08C956F5EF7B486"))
    explicit={REVIEW:"070B30788192257C5C018522900977341B061BAB8C278370915D21641D1B931B",
         CZ_VECTOR:"056B74BACFB9FFD4B284C54D7104A72ED79078E646BE514213907C004C17AF03",
         CZ_VERDICT:"22E084EEF27C519DFCC680176E47AEBD82EF765CC02DC1F1BDB4F7EBE7C95E58",
         MATRIX:"6992D66F6C98CAB91630B81E3AC8073C63B1B10A83264BA8F56F883D9CDAE915"}
    for p,h in explicit.items():
        assert fp(p)["sha256"]==h,p
        marks[str(p)]=fp(p)
    accepted=obj(CZ_VERDICT)
    archived=obj(CZ_VECTOR)
    cp=obj(CP/"C-P_调用账.json")
    assert accepted["passed"] and accepted["physical_key"]==archived["physical_key"]==cp["physical_key"]==KEY
    assert cp["used"]==1 and cp["total"]==12528 and not cp["has_raw_vector"]
    assert cp["right_accepted_lower_N"] is None
    raw=np.asarray(archived["full_corrected_4321"],dtype=float)
    raw.flags.writeable=False
    assert raw.shape==(4321,) and np.array_equal(raw[:-1],np.asarray(accepted["foot_grid_force_N"]).ravel())
    with np.load(MATRIX,allow_pickle=False) as m:
        A=csr_matrix((m["ub_values"],m["ub_columns"],m["ub_rows"]),shape=tuple(m["ub_shape"]))
        eq,rhs,c,work_rhs,lo,hi=(m[k] for k in ("eq","b","c","u","lower","upper"))
        pts,local,area,side=(m[k] for k in ("world","local","area","side"))
    restrict=select(eq,rhs,A,work_rhs,c,lo,hi,side,area,pts)
    f=raw[:-1].reshape(1440,3)
    assert np.all(f[:,:2]==0.) and np.all(f[side==1]==0.)
    L=np.flatnonzero((side==0)&(area>0.))
    R=np.flatnonzero((side==1)&(area>0.))
    assert np.ptp(pts[np.r_[L,R],2])==0.
    right_start=pts[R,:2]-local[R,:2]
    assert np.ptp(right_start,axis=0).max()<1e-14
    # In the C layout, the annotated local CoP halfspaces translate to world coordinates.
    right_norm=3*R+2
    right_rows=A[np.ix_(np.array([11524,11525,11526,11527]),right_norm)].toarray()
    upper_rel=np.array([(local[R,0]-right_rows[0]).mean(),(local[R,1]-right_rows[2]).mean()])
    lower_rel=np.array([(local[R,0]+right_rows[1]).mean(),(local[R,1]+right_rows[3]).mean()])
    assert np.max(abs(right_rows-np.vstack((local[R,0]-upper_rel[0],lower_rel[0]-local[R,0],
                                          local[R,1]-upper_rel[1],lower_rel[1]-local[R,1]))))<1e-15
    right_CoP_lo=lower_rel+right_start[0]
    right_CoP_hi=upper_rel+right_start[0]
    F=fsum(f[L,2])
    mainCoP=(f[L,2]@pts[L,:2])/F
    # This is a necessary centroid shift range at the archived input cap,
    # without choosing any individual F1 right or left cell forces.
    S=float(work_rhs[-1])
    shift_lo=S*(mainCoP-right_CoP_hi)/(F-S)
    shift_hi=S*(mainCoP-right_CoP_lo)/(F-S)
    y_gap=float(pts[R,1].min()-pts[L,1].max())
    assert y_gap>0.
    tangential=(3*np.r_[L,R][:,None]+np.arange(2)).ravel()
    # Rows Fx, Fy and Mz characterize the net-zero tangential directions because
    # Mx,My from tangential forces are multiples of Fx/Fy on the common plane.
    G=eq[np.ix_(ZROWS,tangential)]
    _,sing,V=np.linalg.svd(G,full_matrices=False)
    assert sing[-1]>1e-6
    T=A[np.ix_(np.arange(11528,11540),tangential)].toarray()
    remainder=T-(T@V.T)@V
    differences=np.max(abs(remainder),axis=1)
    assert max(differences)>1e-6
    # The operational guard refuses even an empty attempt to embed an F1 vector.
    try:
        restrict.embed_synthetic(None)
    except PermissionError:
        real_guard=True
    else:
        raise AssertionError("F1 embedding was allowed")
    for name,card in marks.items():
        assert fp(Path(name))==card,name
    save("F1原矩阵只读推导.json",dict(physical_key=KEY,source_fingerprints=marks,
         C_P_shape=[11553,4321],retained_normal_columns=restrict.columns,
         normal_counts={"left":len(L),"right":len(R),"margin":1},
         effective_equality_rows_0=FROWS,structurally_zero_rows_0=ZROWS,
         reduced_equality_singular_values_scaled=restrict.singular_values_scaled,
         retained_original_inequality_rows=restrict.retained_rows,
         automatic_original_inequality_rows=restrict.dropped_rows,
         original_archive_balance_residual=eq@raw-rhs,archive_left_force_N=F,
         archived_CZ_world_CoP_m=mainCoP,left_material_world_y_m=[min(pts[L,1]),max(pts[L,1])],
         right_material_world_y_m=[min(pts[R,1]),max(pts[R,1])],positive_y_separation_m=y_gap,
         working_right_query_upper_N=S,working_right_CoP_rect_world_lo_m=right_CoP_lo,
         working_right_CoP_rect_world_hi_m=right_CoP_hi,
         necessary_left_CoP_shift_at_query_upper_range_world_mm=[1000*shift_lo,1000*shift_hi],
         original_axis_tangent_operator_not_factored_by_whole_body_tangent_wrench_max_coefficient_Nm_per_N=differences,
         pointwise_monotone_left_unloading_excluded_for_positive_right_force=True,
         reverse_equivalence_proved=False,F1_positive_load="undetermined",new_F1_vectors=0,archived_embedding_guard=real_guard,
         LP=0,round_total=12528,remaining=11472))
    print("Read-only F1: 1393 columns, 33 retained rows, lateral gap mm",1000*y_gap,
          "required left CoP shift bounds mm",1000*shift_lo,1000*shift_hi)


if __name__=="__main__":
    main()