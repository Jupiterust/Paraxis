"""Cross-case law feasibility on inner hulls of exact pressure-LP witnesses."""
from ank_common import *


def hull(phase,category,idx,support):
    return dict(category=category,index=idx,angles=np.deg2rad(phase["angles_deg"])[:,:2],
                points=[x for x in support if x["status"]==0])


def solve_hulls(phases,pure_air,ledger,coupled,continuity,zero_roll=False):
    tasks=[p for p in phases if p["points"]]
    widths=[len(p["points"]) for p in tasks]
    off=np.r_[0,np.cumsum(widths)]
    block=5 if coupled else 4
    shape=off[-1]+2*block+1
    loss=shape-1
    eq=[]; eqrhs=[]; ub=[]; ur=[]
    def add(r,base,val):
        a=np.zeros(shape); a[base:base+len(r)]=r
        return a
    def row_policy(leg,angle,ax):
        z=np.zeros(shape)
        at=off[-1]+leg*block
        z[at+ax]=1
        z[at+ax+2]=-angle[ax]
        if coupled:z[at+4]=-angle[1-ax]
        return z
    def pair(aff,phi):
        t=aff.copy(); t[loss]-=1.
        u=-aff; u[loss]-=1.
        ub.extend([t,u]); ur.extend([phi+ROLL_BAND,-phi+ROLL_BAND])
    for i,p in enumerate(tasks):
        q=np.array([x["required_transfer_Nm"] for x in p["points"]])
        eq.append(add(np.ones(widths[i]),off[i],0));eqrhs.append(1.)
        for j in range(2):
            for ax in range(2):
                v=add(q[:,j,ax],off[i],0)-row_policy(j,p["angles"][j],ax)
                pair(v,0.)
    for leg,angles,F in pure_air:
        for k in range(2):
            pair(row_policy(leg,angles,k),F[k])
    if continuity:
        seq=[(i,p) for i,p in enumerate(tasks) if p["category"]=="unload"]
        for (i,p),(j,q) in zip(seq,seq[1:]):
            dx=q["index"]-p["index"]
            state=np.array([x["forces_N"] for x in p["points"]]).reshape(widths[i],18)
            nxt=np.array([x["forces_N"] for x in q["points"]]).reshape(widths[j],18)
            for l,r in zip(state.T,nxt.T):
                a=add(l,off[i],0)-add(r,off[j],0)
                ub.extend([a,-a]); ur.extend([220.*.125*dx]*2)
    if coupled:
        for j in range(2):
            o=off[-1]+block*j
            for k in (2,3):
                for s in (-1,1):
                    z=np.zeros(shape); z[o+k]=-1; z[o+4]=s
                    ub.append(z);ur.append(0.)
    bounds=[(0.,1.)]*off[-1]
    for j in range(2):
        bounds.extend([(0.,0.) if zero_roll else (None,None),(None,None),
                       (0.,0.) if zero_roll else (0.,None),(0.,None)])
        if coupled:bounds.append((None,None))
    bounds.append((0.,None))
    c=np.zeros(shape); c[loss]=1.
    mat=dict(obj=c,eq=sparse.csr_matrix(eq),b=eqrhs,ub=sparse.csr_matrix(ub),u=ur,bounds=bounds)
    fit=ledger.lp(f"inner/{coupled}/{continuity}/{zero_roll}/{len(pure_air)}",mat)
    result=dict(status=int(fit.status),message=str(fit.message),coupled=coupled,continuity=continuity,free_roll=zero_roll,
                air_point_count=len(pure_air),number_sampled=len(tasks))
    if fit.success:
        witness=[]
        for i,task in enumerate(tasks):
            alpha=fit.x[off[i]:off[i+1]]
            q=np.array([x["required_transfer_Nm"] for x in task["points"]])
            F=np.array([x["forces_N"] for x in task["points"]])
            T=np.array([x["torques_Nm"] for x in task["points"]])
            witness.append(dict(category=task["category"],index=task["index"],
                                moments=np.einsum("n,njk->jk",alpha,q),
                                reactions=np.einsum("n,njkl->jkl",alpha,F),
                                motors=alpha@T,weights=alpha,
                                supports=[x["direction"] for x in task["points"]]))
        result.update(extra_loss_Nm=float(fit.x[-1]),law_coefficients_per_leg=fit.x[off[-1]:loss],witness=witness)
    return result


def main():
    ledger=Ledger("intersection","凸包时序回代")
    e0=readl(HERE/"水平与俯仰站立联合可行集.jsonl")
    u=readl(HERE/"卸载逐帧联合可行集.jsonl")
    w=readl(HERE/"切换候选逐事件.jsonl")
    air=readl(HERE/"抬脚摆动再落脚代表姿态.jsonl")
    for top in TOPO:
        rows=[r for r in u if r["case"]==PRIMARY and r["topology"]==top]
        assert len(rows)==17
        x=next(r for r in e0 if r["case"]==PRIMARY and r["topology"]==top and r["key"].endswith("horizontal_E0"))
        basic=[hull(x,"horizontal_E0",0,x["refs"]["C2_remote"]["support"])]
        basic.extend(hull(r,"unload",r["frame"],r["refs"]["C2_remote"]["support"]) for r in rows)
        wout=[]
        for r in w:
            if r["case"]!=PRIMARY or top!=r["topology"]:continue
            p=r.get("pressure_and_torque_polytope",{}).get("C2_remote",{})
            if any(s["status"]==0 for s in p.get("support",[])):
                wout.append(hull(r,r["event"],0,p["support"]))
        ans=[(0,np.deg2rad(r["free_sole"]["angles_deg"]),r["free_sole"]["gravity_axis_Nm"])
             for r in air if r["topology"]==top and r.get("free_sole",{}).get("flight_allowed")
             and r["free_sole"]["locally_restoring"] and r.get("right_support_C2_status")==0]
        for scope,phases,flights in (("17_nodes_plus_horizontal_E0",basic,[]),
                                      ("additional_isolated_wheel_snapshots",basic+wout,ans)):
            for coupled,roll in ((False,False),(False,True),(True,False)):
                result=solve_hulls(phases,flights,ledger,coupled=coupled,continuity=True,zero_roll=roll)
                stream("连续固定规律保守回代.jsonl",dict(topology=top,scope=scope,
                    note="Convex inner hull of verifiable pressure allocations; positive slack is not an impossibility proof.",
                    omitted=[p["category"] for p in phases if not p["points"]],**result))
    print("inner hull calls",ledger.count,flush=True)


if __name__=="__main__":
    main()