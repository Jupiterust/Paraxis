"""Follow up independent zero-load witnesses and a short exact rolling fragment."""
from phase3_execute import *

def cap_replay(ctx,st,geom,key,pack="D",sub="forward"):
    p=mixed(ctx,st,[True,False],[])
    if p is None:return None
    data=a2.n16.hp.CELLDATA["HPT_slot32"]
    bounds=list(p["bounds"])
    for k in range(len(p["xyz"])):bounds[3*k:3*k+2]=[(0.,0.),(0.,0.)]
    x,idx=lp(pack,sub,key,p["obj"],p["eq"],p["b"],p["ub"],p["u"],bounds,
             initial="独立零切向格力复配；单足合扳手由重力唯一确定")
    item=dict(key=key,call=idx,status=int(x.status),pass_=False)
    if x.success:
        got=verify_solution(ctx,p,x.x)
        item.update(pass_=got["pass_"],witness=got)
    save("同帧/"+key+".json",item)
    return {k:v for k,v in item.items() if k!="witness"}

def flat_four(ctx,tr,s):
    """One explicit four-contact correction at s: hold original CPE tilt and horizontal wheel axes."""
    xref,fref,_,_,_=parameters(tr,"C1",s)
    des,sc,feet,law,nt=ctx[1]
    old=tr["end"]
    vv=old["st"]
    origin=np.array([xref[0],0.,xref[5]])
    R=np.eye(3)
    CE=vv["xyz"][0,3]-vv["xyz"][0,0]
    z=des.radius-origin[2]-des.wheel_ratio*CE[2]
    union=m.hp.u.t.cw
    lower = union.m
    if abs(z)>=des.lengths[0]:return None,None,"OC 对应无实根"
    c=np.array([-np.sqrt(des.lengths[0]**2-z*z),z])
    p=c+des.row[4]*CE[[0,2]]
    d,ok=lower.intersect_from_origin(p,des.lengths[1],des.lengths[3],lower.SIDES[1])
    if not ok:return None,None,"OD/DP同支闭环"
    phases=np.deg2rad([lower.planar.azimuth(c),lower.planar.azimuth(d)])
    q=lower.m.orientations(np.tile(phases,(2,1)))
    st=m.hp.n.archived_fixed_axes(des,sc,q,origin,R,0.,m.hp.u.t.cw.d.STANCE,m.hp.u.t.cw.s.TOP,law,nt)
    if st is None:return None,None,"四轮正解上部映射"
    st["design"]=des
    # A_C_450 uses grade=0 with tested_deg=null: maintain the archived horizontal feet.
    st=union.reconstruct_state(st,des,None)
    state=controls(ctx,st,True)
    dx=nr.correction(body_pose(st),xref)
    df=(st["stance"]-fref)*1000.
    state.update(route="C1",s=s,anchor=xref,sole_anchor=fref,body_offset=dx,sole_offset_mm=df,
                 correction="同一C1原锚内的一次显式平面四轮接触校正",requested_pose=body_pose(st),requested_sole=st["stance"])
    if maxabs(dx[:3])>20.+1e-8 or maxabs(dx[3:])>3.+1e-8 or maxabs(df)>20.+1e-8:
        return st,state,"机身或悬足偏差超本段原锚限"
    if state["issues"] or maxabs([g["contact_gap_m"] for g in state["wheels"]])>EPS_G:
        return st,state,"角窗、几何、支链或轮接地超差"
    if min(state["sole_gap_m"])<=EPS_G:return st,state,"预期两足悬空"
    return st,state,None

def arc_check(ctx,prev,cur):
    st_a,st_b=prev[0],cur[0]
    wa=all_wheels(st_a,ctx[1][0]);wb=all_wheels(st_b,ctx[1][0])
    ra=m.hp.jm.rigid(st_a); rb=m.hp.jm.rigid(st_b)
    result=[]
    for i,(a,b) in enumerate(zip(wa,wb)):
        side=a["side"]
        A,B=[np.asarray(t[side]["CPE"]["R_world_from_local"]) for t in (ra,rb)]
        carrier=Rotation.from_matrix(B@A.T).as_rotvec()
        center=np.asarray(b["center"])-a["center"]
        arm=(np.array(a["contact_xyz_m"][0])+np.array(b["contact_xyz_m"][0])-a["center"]-b["center"])/2.
        axial=(a["axis"]+b["axis"])*.5
        roll=np.cross(axial,arm)
        tangent=b["longitudinal"]
        v=center+np.cross(carrier,arm)
        ang=-v@tangent/(roll@tangent)
        error=v+ang*roll
        result.append(dict(wheel=a["wheel"],from_s=prev[1]["s"],to_s=cur[1]["s"],delta_theta_rad=ang,
              signed_arc_m=ang*a["radius"],center_and_geom_contact_dx_m=center,
              material_point_slip_components_m=[error@tangent,error@b["lateral"],error[2]],
              carrier_rotvec_rad=carrier,axis_delta=maxabs(b["axis"]-a["axis"]),speed_parameter="差商除以本段 Δs；给定 ds/dt 后转速为 (Δφ/Δs)·ds/dt",
              exact_family="对这段平面四轮映射，轮心只沿X，CPE姿态和轮轴均保持，φ 随 ΔX/R 积分。"))
    return result

def supplement(ctx):
    tr=make_track(ctx)
    d=j(OUT/"BCD_两向接触及容量门槛.json")
    rows=[]
    p=phase2_key("L","80")
    st0,info=node(ctx,tr,"B1",0.)
    old=mixed(ctx,st0,[True,False],[])
    r0=verify_solution(ctx,old,np.r_[np.array(p["contact"]["grid"])[old["cell"]].ravel(),0.])
    save("同帧/D_B1_080原完整格力重读.json",r0)
    e=cap_replay(ctx,st0,info,"D_B1_080垂向独立复配")
    t1=d["B1_necessary"]["容量两侧前"]
    st=read_pose(t1,ctx)
    anterior=cap_replay(ctx,st,t1,"B1_控制轴超限前最后格力","B","load")
    # Use the bounded event diagnostics only on nodes not tried above.
    for si,route,required in ((.875,"B2",[0,2]),(.125,"C2",[4,5])):
        z,diag=correction(ctx,tr,route,si,required)
        row=dict(route=route,s=si,correction=diag)
        if z is not None:
            st,info=node(ctx,tr,route,si,z)
            row.update(candidate=info)
        rows.append(row)
    C2=[]
    for r in d["one_correction"]:
        if r["route"]!="C2" or "candidate" not in r:continue
        st=read_pose(r["candidate"],ctx)
        ch=unique_zero_load(ctx,st,r["candidate"])
        C2.append(dict(s=r["s"],evidence="左足唯一实际接触，其余力构造为零",
                       diagnostics=ch,original_status=r.get("static")))
    save("D_C2孤立左足_合扳手反证.json",C2)
    # Check a short conditional four-wheel rolling segment before attempting
    # to transfer weight. The s=1/256 value already used its correction above.
    t0=tr["end"]; start=controls(ctx,t0,True);start["s"]=0.
    sequence=[(t0,start)]
    curves=[]
    for s in (1/1024,1/512,1/128,1/32,1/16):
        st,geom,err=flat_four(ctx,tr,s)
        record=dict(route="C1",s=s,geom=geom,issue=err)
        if err is None:
            sol=stat(ctx,st,geom,"C","load",f"C1_{s:.7f}_四轮前缀")
            record["static"]={k:v for k,v in sol.items() if k!="witness"}
            if sol["passed"]:
                sequence.append((st,geom))
        curves.append(record)
    arcs=[]
    accumulated={k:0. for k in RNAMES}
    for a,b in zip(sequence,sequence[1:]):
        vals=arc_check(ctx,a,b)
        for v in vals:
            accumulated[v["wheel"]]+=v["delta_theta_rad"]
            v["phase_from_450_rad"]=accumulated[v["wheel"]]
        arcs.extend(vals)
    # The path has no foot contact and must not be promoted to a transfer.
    save("D_两向补充证据.json",dict(forward80_original_grids_pass=r0["pass_"],forward80_reallocation=e,
         B1_last_pass_before_cap=anterior,secondary_minimal_contact=rows,reverse_wheel_prefix=curves,
         rolling=arcs,reverse_last_conditional_S=sequence[-1][1]["s"],reverse_contact_transfer=None,
         rolling_scope="仅保留实际同轴概念、一段纯滚动核对与具名代理条件。真实安装、摩擦与横桥开放项保留。",
         extra_probes_count={"B":1,"C":6}))
    print("supplement",r0["pass_"],e,anterior,[(r["s"],r["issue"],r.get("static",{}).get("passed")) for r in curves])

if __name__=="__main__":
    supplement(context())
