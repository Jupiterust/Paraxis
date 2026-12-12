"""Refine verified fragments, then stop at the first uncrossed handoff."""
from phase3_cont import *

def b1_try(ctx,tr,s):
    d0=np.zeros(12)
    def signed(d):
        st,info=node(ctx,tr,"B1",s,d,detail=False)
        if st is None:return None
        raw=normalized_move_terms(ctx,tr,"B1",s,d)
        g=unique_zero_load(ctx,st,info)
        if g is None:return None
        t=g["tau"]/CAP
        return np.r_[raw,1.-t,1.+t,(g["cop_edge_mm"]-5)/50.]
    base=signed(d0)
    if base is None:return dict(s=s,issue="缺同装配支线性化")
    step=.001
    derivatives=[]
    for v in np.eye(12)*step:
        pp,mm=signed(v),signed(-v)
        if pp is None or mm is None:return dict(s=s,issue="差分缺同支")
        derivatives.append((pp-mm)/(2*step))
    A=np.array(derivatives).T
    nn=len(base)
    eq=np.eye(12)
    U=np.vstack((np.c_[-A,-np.ones(nn),np.zeros((nn,12))],
        np.c_[eq,np.zeros(12),-eq],np.c_[-eq,np.zeros(12),-eq]))
    sol,call=lp("B","geom",f"B1/{s:g}/一次容量线性校正",np.r_[np.zeros(12),1.,np.full(12,2e-4)],
          Au=U,bu=np.r_[base,np.zeros(24)],box=[(-1.,1.)]*12+[(0.,None)]+[(0.,1.)]*12,
          initial=dict(state=d0,model="线性化含十二轴绝对容量、CoP和几何代理"))
    ans=dict(s=s,call=call,status=int(sol.status))
    if sol.success:
        st,info=node(ctx,tr,"B1",s,sol.x[:12])
        w=unique_zero_load(ctx,st,info)
        ans.update(geometry=info,necessary=w,linear_slack=sol.x[12])
        if w and not info["issues"] and min(info["sole_gap_m"])>-EPS_G and gap(info)>EPS_G and w["normalized"]>w["uncertainty"] and w["cop_edge_mm"]>5.+1e-5:
            ans["replay"]=cap_replay(ctx,st,info,f"B1_{s:g}_容量校正后孤立零轮载","B","load")
    return ans

def finalize_edge(ctx):
    tr=make_track(ctx)
    d=j(OUT/"D_两向补充证据.json")
    b=j(OUT/"BCD_两向接触及容量门槛.json")
    btrials=[b1_try(ctx,tr,s) for s in (1/32.,1/8.)]
    last=d["reverse_last_conditional_S"]
    hi=next(r["s"] for r in d["reverse_wheel_prefix"] if r["s"]>last and r["issue"])
    initial=[last,hi]
    sample=[]
    good=[]
    # Additional three explicit probes localizing the boundary of this
    # particular four-wheel family, keeping the same raw reference.
    for k in range(3):
        if hi-last<=1/256:break
        s=(hi+last)/2
        st,g,why=flat_four(ctx,tr,s)
        item=dict(s=s,geom=g,issue=why)
        if why is None:
            r=stat(ctx,st,g,"C","load",f"C1_{s:.7f}_四轮裕量探针")
            item["static"]={i:v for i,v in r.items() if i!="witness"}
            if r["passed"]:
                last=s;good.append((st,g))
            else:hi=s
        else:hi=s
        sample.append(item)
    if good:
        st,g=good[-1]
        z=stat(ctx,st,g,"D","reverse","D_C1四轮裕量末节点",method="highs-ds")
        independent={k:v for k,v in z.items() if k!="witness"}
        st0,g0,_=flat_four(ctx,tr,0.)
        g0["s"]=0.
        arcs=arc_check(ctx,(st0,g0),(st,g))
    else:
        independent=d.get("independent_last_wheel_snapshot")
        arcs=[r for r in d["rolling"] if r["to_s"]==last]
    ana=[]
    for record in d["secondary_minimal_contact"]:
        if "candidate" not in record or record["route"]!="C2":continue
        mx=record["candidate"]
        st=read_pose(mx,ctx)
        p=mixed(ctx,st,[True,True],[])
        g=p["mass"][1]["CG_m"][:2]
        xleft=min(p["xyz"][:,0]); xright=max(p["xyz"][:,0])
        ftpos=p["st"]["stance"][:,0]
        hull=[float(np.min(ftpos)-.15),float(np.max(ftpos)+.03)]
        ana.append(dict(s=record["s"],cg_projection_xy_m=g,retained_grid_x_m=[xleft,xright],
            actual_plate_hull_x_m=hull,hull_x_gap_m=max(0.,hull[0]-g[0],g[0]-hull[1]),
            physical="双足正法向合力位置必在足底材料凸包，其他接触正隙清零。"))
    # No claim about a wider search domain. Existing early interlock and
    # inverse foot support checks still bound the explored route.
    save("D_停止边界与额外探针.json",dict(B1_capacity_aware=btrials,C1_rolling={
         "initial_s":initial,"final_s":[last,hi],"probes":sample,"last":last,"independent":independent,"arc":arcs
         },C2_two_feet_hull=ana))
    print("final edge",[(r["s"],r.get("replay",{}).get("pass_"),r.get("necessary",{}).get("normalized")) for r in btrials],
          "reverse",last,hi,flush=True)
if __name__=="__main__":
    finalize_edge(context())
