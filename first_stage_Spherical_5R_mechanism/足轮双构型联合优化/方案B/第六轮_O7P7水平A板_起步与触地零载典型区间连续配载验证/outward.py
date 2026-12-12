"""Outward-rounded sub-bounds, with an explicit gap where pose enclosures are absent."""
from time import perf_counter
from collections import Counter
import numpy as np
import mpmath as mp

import curve as Q
from frozen import OUT, save, old


def point(x):
    y=np.asarray(x,dtype=np.float64)
    return y,y


def down(x):
    return np.nextafter(x,-np.inf)


def up(x):
    return np.nextafter(x,np.inf)


def add(a,b):
    return down(a[0]+b[0]),up(a[1]+b[1])


def negate(a):
    return -a[1],-a[0]


def mul(a,b):
    d=np.stack(np.broadcast_arrays(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]))
    return down(np.min(d,axis=0)),up(np.max(d,axis=0))


def val_iv(x):
    return max(np.max(np.abs(x[0])),np.max(np.abs(x[1])))


def dot(a,b,n):
    p=point(0.)
    for j in range(n):
        p=add(p,mul((a[0][...,j],a[1][...,j]),(b[0][...,j],b[1][...,j])))
    return p


def specific_mp(row, k, i, j, precision):
    mp.iv.prec=precision
    total=mp.iv.mpf(0)
    for x,y in zip(row[i],k[:,j]):
        if x and y:
            total+=mp.iv.mpf(float(x))*mp.iv.mpf(float(y))
    exact=total-int(i==j)
    return [float(np.nextafter(float(exact.a),-np.inf)),float(np.nextafter(float(exact.b),np.inf))]


def batch(m,k,a,b,cap):
    # m and k are exact encoded binary64 coefficients here. Integer comparisons
    # and directed neighboring floats enclose each arithmetic operation.
    interval=point(np.zeros((8,8)))
    for j in np.flatnonzero(np.any(k!=0,axis=1)):
        interval=add(interval,mul(point(m[:,j,None]),point(k[j,None,:])))
    residual=add(interval,point(-np.eye(8)))
    absv=np.maximum(abs(residual[0]),abs(residual[1]))
    critical=np.unravel_index(np.argmax(absv),absv.shape)
    # Exact friction directions for the specified regular octagon.
    root2=(down(np.sqrt(2.)),up(np.sqrt(2.)))
    half=mul(root2,point(.5))
    cos_term=add(point(2.),root2)
    cos_pi8=mul((down(np.sqrt(cos_term[0])),up(np.sqrt(cos_term[1]))),point(.5))
    mu=(down(.45),up(.45))
    nf=mul(mu,cos_pi8)
    signs=[(1,0),(half,half),(0,1),(negate(half),half),(-1,0),(negate(half),negate(half)),
           (0,-1),(half,negate(half))]
    directions=[(point(0),point(0),point(-1)),(point(0),point(0),point(1))]
    directions += [(x if isinstance(x,tuple) else point(x),y if isinstance(y,tuple) else point(y),negate(nf)) for x,y in signs]
    margs=[]
    movement=[]
    K=k.reshape(-1,3,8)/Q.SCALE
    for i,e in enumerate(directions):
        normal=(np.array([x[0] for x in e]),np.array([x[1] for x in e]))
        u=point(cap if i==1 else np.zeros(len(cap)))
        sa=add(u,negate(dot(normal,point(a),3)))
        sb=add(u,negate(dot(normal,point(b),3)))
        v=dot((normal[0][None,:],normal[1][None,:]),(np.swapaxes(down(K),1,2),np.swapaxes(up(K),1,2)),3)
        add_response=point(np.zeros(len(cap)))
        for j in range(8):
            add_response=add(add_response,point(np.maximum(abs(v[0][:,j]),abs(v[1][:,j]))))
        s=add(sa,sb)[0]
        nz=add_response[1]>1e-300
        valid=(s>0)&nz
        if np.any(valid):
            movement.append(float(min(down(s[valid]/add_response[1][valid]))))
        margs.append(dict(facet=i,base_endpoint_slack_lower_N=float(min(np.min(sa[0]),np.min(sb[0]))),
                           correction_sensitive_near_active_rows=int(np.sum((s<=0)&nz))))
    # Rigorous binary64 factor scale 8 bounds the absolute row sum.
    row_inf=up(8*val_iv(residual))
    return dict(router_inverse_error_infinity_upper=row_inf,encoded_row_rank_eight=bool(row_inf<1.),
         identity_worst_entry=[int(v) for v in critical],
         identity_entry_interval_binary64=[residual[0][critical],residual[1][critical]],
         contact_endpoint_lower=margs,positive_slack_rows_candidate_scaled_factor_radius_N=min(movement,default=None),
         exact_zero_material_routing=bool(np.all(k.reshape(-1,3,8)[cap==0]==0)
              and np.all(a[cap==0]==0) and np.all(b[cap==0]==0)),
         interval_frozen_pose_targets_enclosed=False,all_constraints_certified=False,
         termination="无源闭环分支、CoM 与上游力矩的严格区间拓展；活动面数值零也需独立恒等式")


def main():
    arr=np.load(OUT/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False)
    entries=[]
    for start,side in Q.F.CASES:
        key=Q.case_id(start,side)
        m=arr[key+"_world_matrix"]
        k=arr[key+"_router"]
        f=arr[key+"_anchors"]
        ts=arr[key+"_times"]
        capacity=arr[key+"_capacity_N"]
        for j,(l,r) in enumerate(zip(ts,ts[1:])):
            begin=perf_counter()
            record=batch(m,k[j],f[j],f[j+1],capacity)
            entries.append(dict(case=key,t0=l,t1=r,depth=0,precision_bit=53,batch="常系数秩和接触基线方向界",
                                elapsed_s=perf_counter()-begin,**record))
        # Re-evaluate the most uncertain encoded right-inverse entry at both signed
        # higher precisions. This cannot bound an unavailable pose extension.
        q=max((x for x in entries if x["case"]==key),key=lambda z:z["router_inverse_error_infinity_upper"])
        j=int(np.where(ts==q["t0"])[0][0])
        index=q["identity_worst_entry"]
        for precision in (128,256):
            begin=perf_counter()
            iv=specific_mp(m,k[j],*index,precision)
            entries.append(dict(case=key,t0=q["t0"],t1=q["t1"],depth=0,precision_bit=precision,
                                batch="独立向外舍入复核固定路由最坏单项",identity_worst_entry=index,
                                high_precision_error_interval=iv,elapsed_s=perf_counter()-begin,
                                termination="仅适用于常系数编码；姿态和式右端仍待包络"))
    assert all(v<=512 for v in Counter(r["case"] for r in entries).values()) and len(entries)<=2048
    save("区间包络独立计数.json",entries)
    print("outward batches",dict(Counter(r["case"] for r in entries)),flush=True)


if __name__=="__main__":
    main()
