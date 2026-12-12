"""Explicit oriented-leg geometry in the original O7P7 branch."""
from co_geom import *
def contact_rotation(ctx,tr,tilt,yaw,bend=None):
    base=tr["end"]["st"]["xyz"][0]
    d=base[5]-base[4]
    R=Rotation.from_euler("x",tilt)
    active_bend=bend
    if bend is None:
        des=ctx[1][0]
        # R_i maps the whole CPE. Both radial contacts use the actual
        # lowest edges. The plane and axle have a common tilt.
        target=(des.aux_radius-des.radius)+(.020-.014)*abs(np.tan(tilt))
        lc=np.hypot(d[0],d[2])
        active_bend=np.arctan2(d[2],d[0])-(np.pi-np.arcsin(target/lc) if d[0]<0 else np.arcsin(target/lc))
        active_bend=(active_bend+np.pi)%(2*np.pi)-np.pi
    return Rotation.from_euler("z",yaw)*R*Rotation.from_euler("y",active_bend)
def spatial(ctx,tr,s,mods,left_params=(0.,0.,None),right_params=(0.,0.,None),detail=True):
    ref,fr,_,_,_=edge.parameters(tr,"C1",s)
    delta=np.asarray(mods)
    pose=NR.shifted(ref,delta)
    origin=pose[[0,1,5]]
    B=edge.rot(pose).as_matrix()
    des,sc,_,law,nt=ctx[1]
    k=M.hp.u.t.cw.m
    orig=tr["end"]["st"]["xyz"][0]
    ankle_ref=tr["end"]["orientation"]
    initialaxes=z.all_wheels(tr["end"],des)
    RY=np.eye(3)[1]
    base_ce=orig[3]-orig[0]
    base_w=orig[4]-orig[0]
    q=[]
    gpres=[]
    for i,preset in enumerate((left_params,right_params)):
        rot=contact_rotation(ctx,tr,*preset)
        axis=rot.apply(initialaxes[2*i]["axis"])
        V=rot.apply(base_ce);w=rot.apply(base_w)
        proj=np.linalg.norm(axis[:2])
        # Spine C is intersection of the sphere about the hip, the
        # unchanged leg plane through the hip, and the required wheel height.
        O=origin+B@np.array([0.,(-.5 if i==0 else .5)*sc.track,0.])
        cz=des.radius*proj+.014*abs(axis[2])-w[2]-O[2]
        eo=np.r_[axis[:2]/proj,0.]
        u=np.cross(UP,eo)
        y0=-axis[2]*cz/proj
        limit=des.lengths[0]**2-cz*cz-y0*y0
        if limit<0.:return None,dict(s=s,issue="OC sphere/plane/Z 无实交")
        C=cz*UP+y0*eo-np.sqrt(limit)*u
        P=C+des.row[4]*V
        L=np.linalg.norm(P)
        U=P/L
        ab=(des.lengths[1]**2-des.lengths[3]**2+L*L)/(2*L)
        qdisc=des.lengths[1]**2-ab*ab
        if qdisc<0:return None,dict(s=s,issue="OD/DP 同支无实交")
        normal=axis if axis[1]>0 else -axis
        opts=[U*ab+sg*np.sqrt(qdisc)*np.cross(normal,U) for sg in (-1,1)]
        initialD=orig[1]-tr["end"]["st"]["hip"][0]
        marker=np.sign(normal@np.cross(P,initialD))
        D=max(opts,key=lambda v:marker*(normal@np.cross(P,v)))
        CD=np.asarray([C,D])@B
        vals=np.c_[np.arctan2(CD[:,0],-CD[:,2]),np.arccos(np.clip(CD[:,1]/des.lengths[:2],-1.,1.))]
        q.append(vals)
        gpres.append(dict(physical="LR"[i],des_C=O+C,des_D=O+D,des_P=O+P,axis=axis))
    # Horizontal foot heading is set by the hinge chain with yaw locked.
    # In the archived chart Roll and Pitch only, local CPE x lies in
    # the sole x/Roll-Pitch plane; solve world yaw via CPE z/x.
    raw=M.hp.n.archived_fixed_axes(des,sc,np.asarray(q),origin,B,pose[3],ankle_ref,M.hp.u.t.cw.s.TOP,law,nt)
    if raw is None:return None,dict(s=s,issue="源闭链映射")
    chart=M.hp.n.chart_of(raw)["rot"]
    REST=M.hp.D.ankle.REST
    X=np.stack([chart[i]@REST[i].T for i in range(2)])
    # In R_sole^T*X = Rx(r) Ry(p), row 0 col 1 is zero. Its second column
    # is Rx(r)*ey, whose horizontal projection is the sole lateral direction.
    yaw=np.arctan2(-X[:,0,1],X[:,1,1])
    foot_R=Rotation.from_euler("z",yaw).as_matrix()
    raw=M.hp.n.archived_fixed_axes(des,sc,np.asarray(q),origin,B,pose[3],foot_R,M.hp.u.t.cw.s.TOP,law,nt)
    if raw is None:return None,dict(s=s,issue="原Yaw锁支链")
    raw["design"]=des
    st=M.hp.u.t.cw.reconstruct_state(raw,des,None)
    terms=edge.controls(ctx,st,detail)
    C_err=max(mx(st["st"]["xyz"][i,:3]-np.array([p["des_C"],p["des_D"],p["des_P"]])) for i,p in enumerate(gpres))
    delta_f=(st["stance"]-fr)*1000
    bd=NR.correction(z.body_pose(st),ref)
    violations=list(terms["issues"])
    if mx(bd[:3])>20+1e-8 or mx(bd[3:])>3+1e-8 or mx(delta_f)>20+1e-8:violations.append("原 C1 足位或机身绝对窗")
    if C_err>1e-7:violations.append("分支或目标C/D/P不吻合")
    return st,dict(s=s,parameters=[mods,left_params,right_params],offset_world=bd,foot_offset_mm=delta_f,
                   foot_world=st["stance"],g_foot=st["pressure_lowest_m"],wheels=terms["wheels"],geom=terms,
                   issues=violations,branch_integrity_error_m=C_err,pose=z.body_pose(st),g_target=gpres)
