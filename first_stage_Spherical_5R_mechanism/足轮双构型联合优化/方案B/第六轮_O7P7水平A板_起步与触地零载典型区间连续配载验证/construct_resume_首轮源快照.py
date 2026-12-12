"""Recover missing raw vectors without exceeding signed per-package budgets."""
from collections import Counter
import numpy as np
from scipy import sparse

import curve as Q
from curve import F, old, OUT, save, read

CONE=np.c_[Q.NORMALS,np.full(8,-Q.FACET)]
BASIS=np.vstack((np.array([[0.,0.,-1.],[0.,0.,1.]]),CONE))


def positive_anchor(study,i,side,t):
    s=F.system(study,i,side,t)
    _,force,_=Q.rhs(study,s)
    row=dict(exact_Fz_LR_N=force,exact_unloading_N=force[int(side=="L")])
    m=F.source.C.prior_contact.split_model(s,row,True)
    bounds=np.array([x[1] for x in m["bounds"][2:-1:3]])
    valid=np.flatnonzero(bounds>0)
    block=sparse.kron(sparse.eye(len(bounds),format="csr"),BASIS,format="csr")
    mask=np.ravel(10*valid[:,None]+np.arange(10))
    controls=block[mask]
    slack_cap=np.tile([0.,1.,0.,0.,0.,0.,0.,0.,0.,0.],(len(valid),1))*bounds[valid,None]
    normalizer=np.repeat(bounds[valid],10).reshape(-1,1)
    lifted=sparse.hstack((controls,sparse.csr_matrix((len(mask),1)),normalizer),format="csr")
    p=dict(eq=sparse.hstack([m["eq"],sparse.csr_matrix((len(m["b"]),1))],format="csr"),
           b=m["b"], ub=sparse.vstack([sparse.hstack([m["ub"],sparse.csr_matrix((len(m["u"]),1))]),lifted],format="csr"),
           u=np.r_[m["u"],slack_cap.ravel()],obj=np.r_[np.zeros(len(m["obj"])),-1.],
           bounds=m["bounds"]+[(0.,.5)])
    r=Q.solve("B" if i==0 else "C",f"{F.case_id(i,side)}/{t:.9f}/positive_grid_clearance",p)
    if not r.success:
        return None,dict(lp_status=int(r.status))
    f=r.x[:-2].reshape(-1,3)
    q=Q.checks(s,f)
    q["relative_minimum_cell_clearance"]=r.x[-1]
    return f,q


def compatible_route(matrix,mid,cap):
    b=Q.SCALE[:,None]*matrix
    gram=np.zeros((8,8))
    weighted=np.zeros((matrix.shape[1],8))
    cells=[]
    ranks=Counter()
    for j in np.where(cap>0)[0]:
        slack=np.r_[0.,cap[j],np.zeros(8)]-BASIS@mid[j]
        active=slack<=2e-10
        _,sv,vt=np.linalg.svd(BASIS[active],full_matrices=True)
        rank=int(sum(sv>1e-10))
        u=vt[rank:].T
        if not u.size:
            continue
        movable=np.linalg.norm(BASIS@u,axis=1)>1e-10
        if not np.any(movable):
            continue
        space_slack=float(np.min(slack[movable]))
        if space_slack<=0.:
            continue
        w=max(space_slack,2e-10)
        part=b[:,3*j:3*j+3]
        z=(w*u)@(w*u).T@part.T
        gram+=part@z
        weighted[3*j:3*j+3]=z
        cells.append((int(j),int(3-rank)))
        ranks[rank]+=1
    cond=float(np.linalg.cond(gram))
    if not np.isfinite(cond) or cond>=1e12:
        # Archive the singular-direction reason and preserve a continuous affine fallback.
        k=np.zeros((matrix.shape[1],8))
        return k,dict(selected_cells_and_rank=cells,condition_number=cond,
                      binary64_identity_residual=1.,reason="active-face compatible right inverse not established")
    k=np.linalg.solve(gram,weighted.T).T*Q.SCALE
    ident=float(np.max(abs(matrix@k-np.eye(8))))
    assert ident<1e-7
    return k,dict(selected_cells_and_rank=cells,condition_number=cond,
                  binary64_identity_residual=ident,active_face_ranks=dict(ranks))


def main():
    calls=Q.journal()
    assert Counter(x["pack"] for x in calls)=={"B":14,"C":4}
    save("BC_系数构造中断与续接登记.json",dict(
         initial_accounted_calls=len(calls),reason="第一版路由在触边格仅取严格内部自由度，出现秩或条件数问题。18 次锚点返回已记账，未持久化原始锚点向量。",
         recovery="复用已持久化的全部归档向量。用 B 包余量各侧增加一个中点宽裕锚点。末段沿用九个原始内点。路由允许共同活跃面的切向自由度。",
         old_source_sha256=F.sha(OUT/"curve_首轮源快照.py"),current_source_sha256=F.sha(OUT/"curve.py")))
    archive=Q.grid_from_archives()
    study=F.source.C.study_from_source()
    done=[]
    for side in "LR":
        t=.5
        f,q=positive_anchor(study,0,side,t)
        if f is not None and q["point_numerically_passes"]:
            archive[0,side,t]=f
        done.append(dict(i=0,side=side,t=t,checks=q,used=(0,side,t) in archive))
        if (0,side,t) in archive:
            np.save(OUT/("BC_新中点_"+side+".npy"),f)
    save("BC_接续采用锚点详表.json",done)
    Q.route=compatible_route
    arrays={}
    config={}
    for i,side in F.CASES:
        key=F.case_id(i,side)
        bundle,m,cap,rows=Q.coeffs(study,i,side,archive)
        for suffix,data in zip(("times","anchors","targets","router"),bundle):
            arrays[key+"_"+suffix]=data
        arrays[key+"_world_matrix"]=m
        arrays[key+"_capacity_N"]=cap
        arrays[key+"_material_id"]=F.system(study,i,side,0.)["ids"]
        config[key]=rows
        print("curve",key,len(rows),[(j,round(r["condition_number"],1)) for j,r in enumerate(rows)],flush=True)
    np.savez_compressed(OUT/"BC_连续纠偏系数及端点原始格力.npz",**arrays)
    save("BC_连续曲线路由条件.json",config)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
