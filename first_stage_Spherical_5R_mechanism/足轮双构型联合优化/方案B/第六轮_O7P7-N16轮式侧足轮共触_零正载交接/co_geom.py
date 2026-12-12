"""Once released, WA-L is the only wheel permitted to open. Planar explicit inverse."""
from co_model import *
from co_a import cross
def flat_planar(ctx,tr,s,bend,body_delta=(0.,0.,0.)):
    ref,aref,_,_,_=edge.parameters(tr,"C1",s)
    gx,gz,pitch_delta=np.array(body_delta)
    origin=np.array([ref[0]+gx,0.,ref[5]+gz])
    wrot=Rotation.from_euler("y",-ref[3]+pitch_delta)
    Rot=wrot.as_matrix()
    pitch=ref[3]-pitch_delta
    des,sc,_,law,nt=ctx[1]
    base=tr["end"]
    body=base["st"]
    arg=body["xyz"][0,3]-body["xyz"][0,0]
    branch=M.hp.u.t.cw.m
    angles=[]
    for i,pval in enumerate((bend,0.)):
        rot=Rotation.from_rotvec([0,pval,0])
        CE=rot.apply(arg)
        zz=des.radius-origin[2]-des.wheel_ratio*CE[2]
        if abs(zz)>=des.lengths[0]:return None,dict(issue="OC 无同支实根",s=s)
        C=np.array([-np.sqrt(des.lengths[0]**2-zz**2),zz])
        P=C+des.row[4]*CE[[0,2]]
        D,ok=branch.intersect_from_origin(P,des.lengths[1],des.lengths[3],branch.SIDES[1])
        if not ok:return None,dict(issue="OD／DP 无同支实根",s=s)
        cd=np.c_[[C[0],D[0]],[0,0],[C[1],D[1]]]@Rot
        phase=np.arctan2(cd[:,0],-cd[:,2])
        angles.append(np.c_[phase,[np.pi/2]*2])
    raw=M.hp.n.archived_fixed_axes(des,sc,np.array(angles),origin,Rot,pitch,M.hp.u.t.cw.d.STANCE,
                                    M.hp.u.t.cw.s.TOP,law,nt)
    if raw is None:return None,dict(issue="世界状态未重建",s=s)
    raw["design"]=des
    st=M.hp.u.t.cw.reconstruct_state(raw,des,None)
    body_pose=z.body_pose(st)
    diff=NR.correction(body_pose,ref)
    difff=(st["stance"]-aref)*1000
    wheel=z.all_wheels(st,des)
    fcs=M.foot_geometry(st,ctx[-1],False)
    stat=edge.controls(ctx,st,False)
    mass=M.mass_book(st,ctx,fcs)[1] if not any(f["k"]["stop"] for f in fcs) else None
    tt=dict(ref_pose=ref,ref_foot=aref,body=body_pose,body_offset=diff,sole_offset_mm=difff,s=s,bend_rad=bend,
            joint_deg=st["motor_deg"],ankle_deg=[f.get("angle_deg") for f in fcs],
            feet_gap_m=st["pressure_lowest_m"],sole_xyz=st["stance"],wheel=wheel,geom=stat,
            global_CG=None if mass is None else mass["CG_m"],body_delta=body_delta,baseline_branch="wheel_root_1，C 负根＋原D支",
            werr=max(abs(wheel[k]["contact_gap_m"]) for k in (0,2,3)),
            model_scope="水平足板、宿主y固定、右CPE保持归档角，初始两主轮+右辅轮；左副轮只允许释放")
    margins=np.r_[20-abs(diff[:3]),3-abs(diff[3:]),20-abs(difff).ravel()]
    tt["min_absolute_margin"]=min(margins)
    issues=list(stat["issues"])
    if min(margins)<-1e-8:issues.append("原参考姿态或足位越绝对窗")
    if tt["werr"]>1e-7:issues.append("三轮接地误差")
    tt["issues"]=issues
    return st,tt

def release_angle(ctx,tr):
    # Footboard is horizontal and left leg remains in world XZ.
    # Rotation of E-W about y changes only the left sole height. The 14 mm
    # offset is at the Roll axis: with zero Roll both offset terms cancel.
    e0=tr["end"]
    w=z.all_wheels(e0,ctx[1][0])[0]
    E=e0["st"]["xyz"][0,3]
    tip=E-w["center"]
    r=np.hypot(tip[0],tip[2])
    a0=np.arctan2(tip[2],tip[0])
    assert abs(E[2]-e0["stance"][0,2])<1e-9
    # z(E) = Rwheel + r sin(a0-bend); horizontal 8mm slab bottom z(E)-.05.
    b=a0-np.arcsin((.05-w["radius"])/r)
    return b,dict(tip=tip,radial_r=r,initial_elevation_rad=a0,wheel_radius=w["radius"],
                  final_bend_deg=np.rad2deg(b),formula="Rwm + |E-W|*sin(a0-bend)-0.050m",
                  degen="平面左 Roll≈0，轴偏置在水平姿态下抵消；同分支小角逆解")

if __name__=="__main__":
    ctx,tr,states,anc=frozen()
    val,meta=release_angle(ctx,tr)
    print("bend",np.rad2deg(val))
    for s in (0.,17/1024,1/16,1/8,1/4):
        st,k=flat_planar(ctx,tr,s,val)
        print(s,k.get("issues",k.get("issue")),k.get("sole_offset_mm"),k.get("joint_deg"))
