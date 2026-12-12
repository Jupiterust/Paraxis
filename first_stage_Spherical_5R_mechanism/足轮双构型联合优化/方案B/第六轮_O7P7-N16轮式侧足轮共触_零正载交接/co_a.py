"""A: same-point algebra only. Frozen J/AA stencil is the approved Stage III derivative."""
from co_model import *
from scipy.spatial import ConvexHull
def cross(vec):
    x,y,z0=vec
    return np.array([[0,-z0,y],[z0,0,-x],[-y,x,0.]])
def offset(st,i):
    c=st["base"][i,1]
    R=st["base"][i,0]
    S=st["stance"][i]
    return R-S,c-R
def spectrum(A):
    _,s,V=np.linalg.svd(A,full_matrices=True)
    tol=max(A.shape)*np.finfo(float).eps*s[0]
    return dict(rank=[int(sum(s>tol*f)) for f in (.1,1,10,100)],tol=tol,sv=s,V=V)
def matrix(st,rw,release=None,one_edge=None,edge_set=False):
    v=st["st"]
    origin=v["hip"].mean(axis=0)
    labels=["body_vx","body_vy","body_vz","body_wx","body_wy","body_wz"]+[f"{s}_q{j}" for s in "LR" for j in range(4)]
    labels+=[f"{s}_{k}" for s in "LR" for k in ("rolldot","pitchdot","sole_yawdot")]+[r+"_spin" for r in z.RNAMES]
    v_scale=np.r_[[.1]*3,[1.]*21]
    A=[];D=[];g=[];rmeta=[];tw=[]
    def row(a,key,measure,split):
        A.append(a);rmeta.append(dict(row=key,unit=measure,scale=split))
    for i in range(2):
        ix=slice(6+4*i,10+4*i)
        j0=14+3*i
        arm_R,arm_P=offset(st,i)
        a_R,a_P=st["axes"][i,:2]
        Om=np.zeros((3,24));Om[:,3:6]=np.eye(3);Om[:,ix]=v["AA"][i]
        hips=np.zeros((3,24));hips[:,:3]=np.eye(3)
        T=Om.copy();T[:,j0:j0+3]-=np.stack((a_R,a_P,UP),axis=1)
        for k in range(3):row(T[k],f"{'LR'[i]} CPE—足板角速度闭合 {'xyz'[k]}","rad/s",1.)
        E=hips.copy()
        E[:,3:6]=-cross(v["xyz"][i,3]-origin)
        E[:,ix]=v["J"][i,3]
        foot=E.copy()
        foot[:,j0]-=np.cross(a_R,arm_P)
        foot[:,j0+2]-=np.cross(UP,arm_R+arm_P)
        D.append(foot[2])
        tw.append(dict(cpe_omega=Om,sole_origin_velocity=foot,sole_heading_rate_unit_column=j0+2))
        for k,W in enumerate(rw[2*i:2*i+2]):
            identifier=W["wheel"]
            J=hips.copy();J[:,3:6]=-cross(W["center"]-origin)
            J[:,ix]=v["J"][i,4+k]
            n=W["axis"]
            contacts=np.array(W["contact_xyz_m"])
            if edge_set and identifier in one_edge and identifier[:2]=="WM":
                contacts=contacts[0]+np.array([-.014,.014])[:,None]*W["axis"]
            if one_edge and identifier in one_edge:
                # This operation releases one tread band, not a physical wheel;
                # the opposite band is a unilateral opening condition.
                selection=one_edge[identifier]
            else:selection=set(range(len(contacts)))
            for c,point in enumerate(contacts):
                arm=point-W["center"]
                V=J-cross(arm)@Om
                V[:,20+2*i+k]+=np.cross(n,arm)
                if identifier!=release and c in selection:
                    for d,axis in (("normal",UP),("roll",W["longitudinal"]),("side",W["lateral"])):
                        row(axis@V,f"{identifier}:{c}:{d}","m/s",.1)
                else:g.append(dict(wheel=identifier,point=c,normal=V[2]))
    A=np.array(A)
    r_scale=np.array([n["scale"] for n in rmeta])
    G=A*v_scale/r_scale[:,None]
    s=spectrum(G)
    rank=s["rank"][1]
    Null=s["V"][rank:].T
    decline=D[0]*v_scale
    best=-Null@(Null.T@decline)
    gain=mx(best)
    if gain>1e-8:best/=gain
    sol=v_scale*best
    raw=mx(A@sol)
    open_rate=[dict(wheel=n["wheel"],point=n["point"],mps=n["normal"]@sol) for n in g]
    one_sided=all(r["mps"]>=-1e-8 for r in open_rate)
    answer=dict(route="four" if release is None else release,band_variant=one_edge,rows=rmeta,columns=labels,
                column_scale=v_scale,row_scale=r_scale,raw=A,scaled=G,rank=s["rank"],threshold=s["tol"],singular=s["sv"],
                null_basis_scaled=Null,zero_threshold_mps=1e-8,row_scaling="translation 0.1 m/s, angular 1 rad/s",
                normalized_gap_projected=np.linalg.norm(Null.T@decline),witness_velocity=sol,
                witness_residual=raw,sole_velocity_mps=[D[0]@sol,D[1]@sol],
                world_candidate_by_foot=[x["sole_origin_velocity"]@sol for x in tw],
                new_contact_opening=open_rate,
                point_mins_comove="8 mm material outline horizontal; lowest nodes share the exact same z rate, sole angular velocity is yaw only",
                left_descend=bool(gain>1e-8 and D[0]@sol<-1e-8 and raw<1e-7 and one_sided))
    return answer

def reserve(anchors,release=None):
    pts=np.vstack([r["contact_xyz_m"] for r in anchors["wheel"] if r["wheel"]!=release])
    xy=anchors["mass"]["CG_m"][:2]
    bb=ConvexHull(pts[:,:2])
    margin=-max(bb.equations[:,:2]@xy+bb.equations[:,2])
    return dict(Cg=xy,xy_outline=pts[bb.vertices,:2],margin_m=margin,necessary=bool(margin>1e-8),
                scope="仅垂直合反力几何必要条件，轴矩等另验")

def analyze(ctx,tr,states,anchors):
    data=[]
    for st,W in zip(states,anchors):
        nw=z.all_wheels(st,ctx[1][0])
        ordinary=matrix(st,nw)
        variants=[]
        for s in ("L","R"):
            for band in ({0,1},{2,3}):
                v=matrix(st,nw,one_edge={f"WA-{s}":band})
                v["band_variant"]={k:sorted(a) for k,a in v["band_variant"].items()}
                variants.append(v)
        for q in (0,1):
            for side in "LR":
                v=matrix(st,nw,one_edge={f"WM-{side}":{q},f"WA-{side}":{q*3+1-q}},edge_set=True)
                v["band_variant"]={key:sorted(a) for key,a in v["band_variant"].items()}
                variants.append(v)
        release=[]
        for w in RNAMES:
            a=matrix(st,nw,release=w)
            a["subset"]=reserve(W,w)
            release.append(a)
        data.append(dict(key=W["key"],flat_family=dict(z_rate=0., finite="固定 CPE 空间姿态的四轮平面族，两轮位置固定至CPE，足板水平且锁Yaw，故足隙恒定。"),
             strict_four=ordinary,single_tread_variants=variants,release=release,
             wheel_loads=[v["resultant_N"] for v in W["force"]]))
    return data

def execute_A():
    signed,stamp=precheck()
    c,t,st,anchors=frozen()
    spans=analyze(c,t,st,anchors)
    save("A_两锚点原姿态载荷相位.json",anchors)
    save("A_速度矩阵与卸轮条件.json",spans)
    for p in OUT.glob("co_*.py"):
        signed[p]=dict(path=str(p),actual=sha(p),expected=sha(p),bytes=p.stat().st_size,expected_from="本轮独立代码快照")
    actual=z.check_actual(signed)
    assert not ledger()
    save("A0_指纹与前置账.json",dict(**stamp,actual=actual,A_calls=0,boxes=0,combined_trace="归档内容及实际装载分别核验",
                                    implementation={p.name:sha(p) for p in OUT.glob("co_*.py")}))
    print([(r["key"],r["strict_four"]["rank"],r["strict_four"]["sole_velocity_mps"],
          [(q["route"],q["left_descend"],q["sole_velocity_mps"][0],q["subset"]["margin_m"]) for q in r["release"]],
          [(q["band_variant"],q["left_descend"],q["sole_velocity_mps"][0]) for q in r["single_tread_variants"]]) for r in spans])
    return spans

if __name__=="__main__":execute_A()
