"""Rebuild curves solely from persisted physical anchors. No optimizer invocation."""
from collections import Counter

import numpy as np

import construct_resume as R
import curve as Q
from frozen import OUT, old, save, case_id


def route(matrix,mid,cap):
    blocks=[]
    spans=[]
    transformed=[]
    b=Q.SCALE[:,None]*matrix
    for j in np.where(cap>0)[0]:
        slack=np.r_[0.,cap[j],np.zeros(8)]-R.BASIS@mid[j]
        _,sv,vt=np.linalg.svd(R.BASIS[slack<=2e-10],full_matrices=True)
        r=int(sum(sv>1e-10))
        u=vt[r:].T
        if not u.size:
            continue
        movable=np.linalg.norm(R.BASIS@u,axis=1)>1e-10
        if not np.any(movable):
            continue
        weight=float(np.min(slack[movable]))
        if weight<=0:
            continue
        blocks.append((int(j),u,weight))
        spans.append(3-r)
        transformed.append(b[:,3*j:3*j+3]@u)
    k=np.zeros((matrix.shape[1],8))
    attempts=[]
    for weight_type in ("slack","uniform"):
        w=[q[2] if weight_type=="slack" else 1. for q in blocks]
        coefficients=np.hstack([v*a for v,a in zip(transformed,w)])
        u,sv,vh=np.linalg.svd(coefficients,full_matrices=False)
        rank=int(np.sum(sv>max(sv)*1e-12))
        diag=dict(type=weight_type,sv=sv,rank=rank)
        attempts.append(diag)
        if rank!=8:
            continue
        inv=((vh.T/sv)@u.T)*Q.SCALE
        q0=0
        for (j,span,_),width,weight in zip(blocks,spans,w):
            k[3*j:3*j+3]=weight*span@inv[q0:q0+width]
            q0+=width
        error=float(np.max(abs(matrix@k-np.eye(8))))
        diag["identity_residual"]=error
        if error<=1e-7:
            return k,dict(attempts=attempts,selected_cells=len(blocks),router_type=weight_type,
                          condition_number=float(sv[0]/sv[-1]),binary64_identity_residual=error)
    return np.zeros_like(k),dict(attempts=attempts,selected_cells=len(blocks),router_type="affine fallback",
                                 condition_number=None,binary64_identity_residual=1.,
                                 reason="selected tangent span does not yield dependable inverse")


def main():
    archive=Q.grid_from_archives()
    for side in "LR":
        filename=OUT/("BC_新中点_"+side+".npy")
        if filename.exists():
            archive[0,side,.5]=np.load(filename,allow_pickle=False)
    study=Q.F.source.C.study_from_source()
    Q.route=route
    arrays={}
    config={}
    save("BC_无调用系数恢复记录.json",dict(
        retained_start_and_return_records=len(Q.journal()),reason="活动面加权 Gram 正规方程的回代误差超出路由构造条件",
        solution="从同一组持久化端点、内点和两个新增中点出发，改用不平方条件数的薄 SVD；必要时仅保留仿射候选",
        prior_source_sha=Q.F.sha(OUT/"construct_resume_首轮源快照.py"),additional_solves=0))
    for i,side in Q.F.CASES:
        key=case_id(i,side)
        coeff,m,p,details=Q.coeffs(study,i,side,archive)
        for suffix,d in zip(("times","anchors","targets","router"),coeff):
            arrays[key+"_"+suffix]=d
        arrays[key+"_world_matrix"]=m
        arrays[key+"_capacity_N"]=p
        arrays[key+"_material_id"]=Q.F.system(study,i,side,0.)["ids"]
        config[key]=details
        print("router",key,dict(Counter(d["router_type"] for d in details)),flush=True)
    np.savez_compressed(OUT/"BC_连续纠偏系数及端点原始格力.npz",**arrays)
    save("BC_连续曲线路由条件.json",config)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
