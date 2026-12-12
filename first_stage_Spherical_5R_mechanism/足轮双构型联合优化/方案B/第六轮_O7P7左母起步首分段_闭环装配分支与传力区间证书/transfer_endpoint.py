"""Gate 2 endpoint test along the certified root, without altering the stored curve."""
import time
from collections import Counter
import numpy as np
import mpmath as mp

import branch_certificate as g
from inputs import OUT, HIST, old, f, save, rows, write, digest, CAP, LEDGER

iv=mp.iv


def exact_local(c,t,j=0):
    body=[g.enc(a)+t*(g.enc(b)-g.enc(a)) for a,b in zip(c["standard_reference_body"],c["next_reference_body"])]
    R=g.rotation(body)
    h=g.enc(c["offset_m"])
    sole=g.vector(c["frozen_feet_world_m"][j])
    o=g.add((body[0],body[1],body[5]),g.mxv(R,(0,g.enc(c["frozen_track_m"])*g.enc(2*j-1)/2,0)))
    a=o[2]-sole[2]-h
    b=sole[1]-o[1]
    return a,b,h


def rank_bound(m,k):
    # Row units are converted by the archived numerical reference scales.
    # The transformation is a similarity on M K and an ordinary scaling on M.
    scale=[g.enc(x) for x in (1,1,1,20,20,20,1,20)]
    e_norm=0.
    m_norm=0.
    rows_abs=[]
    for i,mi in enumerate(m):
        residual=[]
        for j,col in enumerate(k.T):
            s=sum(g.enc(a)*g.enc(b) for a,b in zip(mi,col) if a!=0 and b!=0)
            residual.append(abs(scale[i]*(s-int(i==j))/scale[j]))
        rows_abs.append(g.bounds(sum(residual)))
        e_norm=max(e_norm,g.upper(sum(residual)))
        m_norm=max(m_norm,g.upper(sum(abs(g.enc(a))*scale[i] for a in mi if a!=0)))
    return e_norm,m_norm,rows_abs


def verify_source(d):
    # Sole-side weights' world Y equals their Roll-pivot world Y. The fixed
    # horizontal A-board mass correction changes X,Z only. CPE and carrier
    # components start downstream in real_model.masses' local_g indexing and
    # contribute zero to qg on the physical-left Roll row.
    study=f.source.C.study_from_source()
    parts=study.spec["parts"]
    assert study.spec["id"]=="AA2"
    sole=[p for p in parts if p["host"]=="sole"]
    assert all(float(p["offset_mm"][1])==0. for p in sole)
    assert np.all(old.hp.MASS_DELTA[1:]==0.)
    assert old.hp.n.FOOT_CG[1]==0.
    assert all(x["ankle_frame_R"]==[[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]]*2 for x in d["historical_samples"])
    assert np.asarray(old.stage.SIGNS).tolist()==[1.,1.,-1.,1.]
    return dict(AA2_sole_parts=sole,source="real_model.masses -> local_g, hp_load.augmented -> A-board delta, hp3.INDEX/SIGNS",
           foot_CoM_local_y_m=float(old.hp.n.FOOT_CG[1]),board_CoM_delta_y_m=float(old.hp.MASS_DELTA[1]),
           gravity_Roll_left_Nm_exact=0.)


def inspect(c, raw, prec, which):
    arr=rows(LEDGER)
    gate=2
    assert sum(x["gate"]==gate for x in arr)<CAP[gate]
    now=time.perf_counter()
    iv.prec=prec
    t=iv.mpf("0.5")
    a,b,h=exact_local(c,t)
    rr=iv.atan2(b,a)
    bp,kp=g.enc(old.BP),g.enc(old.KP)
    Hstar=bp-kp*rr
    Hblob=g.enc(raw["target_H7"])
    four=iv.mpf(0)
    near=[]
    for s in range(4):
        four=iv.atan2(b+h*iv.sin(four),a+h*iv.cos(four))
        near.append(g.bounds(four))
    old_extension=bp-kp*four
    delta=Hstar-Hblob
    fixed_limit_four=old_extension-Hblob
    e,mn,all_bounds=rank_bound(raw["M"],raw["K"])
    # If ||Q-I||_infty <1, Q is injective. The normalized left-Nm
    # component is known and gives a lower bound for an actual force jump.
    norm_delta=g.enc(20.)*abs(delta)
    jump_lb=(1-g.enc(e))*norm_delta/g.enc(mn)
    rr0=g.bounds(rr)
    record=dict(id=len(arr)+1,gate=gate,t=[.5,.5],depth=0,
       state_box={"roll_root_rad":rr0,"twist_root_rad":[0.,0.],"matches_gate1_box_id":1},
       precision_bit=prec,method="锁定点严格根复算与归档 H / K 两路独立审计",purpose=which,
       exact_branch_roll_rad=rr0,AA2_H_leftRoll_Nm=g.bounds(Hstar),
       archived_H_leftRoll_Nm=raw["target_H7"], archived_H_leftRoll_hex=raw["target_H7"].hex(),
       branch_H_leftRoll_minus_archive_Nm=g.bounds(delta),
       branch_delta_excludes_zero=g.upper(delta)<0. or g.lower(delta)>0.,
       archived_four_update_real_reconstruction_roll_rad=near,
       four_pass_real_extension_H_leftRoll_minus_archive_Nm=g.bounds(fixed_limit_four),
       four_pass_sign_resolved=g.upper(fixed_limit_four)<0. or g.lower(fixed_limit_four)>0.,
       right_inverse_scaled_identity_error_inf_upper=e,scaled_identity_row_bounds=all_bounds,
       physical_wrench_operator_scaled_infty_upper=mn,
       strict_branch_candidate_force_jump_infty_lower_N=max(0.,g.lower(jump_lb)),
       candidate_limit_equals_stored_right_endpoint_on_strict_branch=False if (g.upper(delta)<0. or g.lower(delta)>0.) and e<1. else None,
       stop="端点函数取值按归档，但严格闭环根的单侧极限与该原始数组不同",
       elapsed_s=time.perf_counter()-now)
    write(LEDGER,record)
    print(prec,record["branch_H_leftRoll_minus_archive_Nm"],record["four_pass_real_extension_H_leftRoll_minus_archive_Nm"],e,flush=True)
    return record


def run():
    gate=f.read(OUT/"关口一闭环证书及公共端点.json")
    assert gate["certified"] and not any(x["gate"]>1 for x in rows(LEDGER))
    c=f.read(OUT/"冻结几何常数与已归档点值.json")
    provenance=verify_source(c)
    with np.load(HIST/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as ar:
        raw=dict(M=ar["000_L_world_matrix"],K=ar["000_L_router"][0],target_H7=float(ar["000_L_targets"][1,7]))
        ci=[]
        for prec,label in ((53,"初步向外界"),(128,"独立精度复核"),(256,"区分严格根与四次固定更新的端点差异")):
            ci.append(inspect(c,raw,prec,label))
    assert all(x["candidate_limit_equals_stored_right_endpoint_on_strict_branch"] is False for x in ci)
    save("关口二严格根传力目标端点冲突.json",dict(entered=True,passed=False,
         relation="true limit=archived midpoint grid + K(H_exact_mid-H_archived_mid). K injective, H_leftRoll differs.",
         original_endpoint_grid_unmodified=True,strict_real_root_endpoint_continuity=False,
         source_consistency=provenance,results=ci,
         other_terms="端点连续性是必验项。其他 H 分量全段余项、八腿轴等停止在本关，未形成全段证书。",
         third_gate_entered=False))
    print("gate 2 stop: strict-root endpoint mismatch",flush=True)


if __name__=="__main__":
    with old.n.free_roll_model():
        run()
