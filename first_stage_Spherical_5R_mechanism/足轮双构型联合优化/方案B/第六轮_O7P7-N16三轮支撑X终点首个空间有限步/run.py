"""Signed A→B→C→D sequence, unique physical endpoint."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from static import *

def D_reassemble(X,k,g,st,w,C,roots,proof,dphase,ctx,z):
    ds=ctx[1][0]
    # Independent FK from the frozen spherical rays and the historical
    # forward D/P construction. The B formula constructs D from a given P;
    # the old routine constructs P from independently reconstructed C/D.
    bodyR=bodyrot(g["body"]).as_matrix()
    hip=st["st"]["hip"]
    m=z.m.hp.n.m.m
    p,n,reg=m.leg_geometry(ds,st["st"]["q"])
    p=p@bodyR.T+hip[:,None,:]
    target=ar([[s[name] for name in "CDPEWA"] for s in roots])
    assert np.all(reg) and mx(p-target)<1e-12
    orig_R=bodyrot(X["body"]).as_matrix()
    world_turn=(Rotation.from_matrix(bodyR)*Rotation.from_matrix(orig_R).inv()).as_rotvec()
    Bp=ar(g["body"])[[0,1,5]];b0=ar(X["body"])[[0,1,5]]
    dsR=ar([0.,0.,float(C["yaw"])*.1])
    assert mx(world_turn-dsR)<1e-12
    calc=[]
    for i,(q,H) in enumerate(zip(p,hip)):
        A,D,P,E,W,aux=q
        closed={}
        for tag,val in (("OC",A-H),("OD",D-H),("CP",P-A),("DP",P-D),("CE",E-A)):
            closed[tag]=np.linalg.norm(val)-k[tag]
        plane=n[i]@bodyR.T
        assert mx(ar(st["orientation"][i])[:,2]-UP)<1e-12
        calc.append(dict(side="LR"[i],errors=closed,physical_axle=plane,
             left_or_right_gamma_rad=np.arctan2(-(E-A)[2],(E-A)[0]),reference_foot_world_m=E))
    whole=[]
    # Check the target pose by rebuilding free-wheel nonpenetration and
    # retained patches from the independent forward wheel center, radius,
    # and actual rotation. There is no extra physical point.
    for i,card in enumerate(w):
        n1=calc[i//2]["physical_axle"]
        center=p[i//2,4+(i%2)]
        axis_pos=[0.] if i%2==0 else [-.012,-.020,.012,.020]
        pts=ar([center-card["radius"]*UP+t*n1 for t in axis_pos])
        if i in KEEP:assert mx(pts[:,2])<1e-7
        else:assert min(pts[:,2])>0
        assert mx(pts-card["contact_xyz_m"])<1e-12
        whole.append(dict(wheel=card["wheel"],contact_positions_world_m=pts,centre_equation_residual_m=mx(center-card["center"])))
    c_phi=ar([calc[0]["left_or_right_gamma_rad"],calc[1]["left_or_right_gamma_rad"]])
    assert abs(c_phi[0]-float(C["gamma"][0])-float(C["beta"])*.1)<1e-12
    phi1=np.arctan2(-roots[0]["CE_z"],roots[0]["CE_x"])
    root0=point(mp.mpf(0),mp.mpf(0),0,C)
    phi0=np.arctan2(-float(root0["CE_z"]),float(root0["CE_x"]))
    W1=roots[0]["W"];O1=roots[0]["O"]
    W0=ar(X["position_reconstructed"][0]["W"]);O0=ar(X["position_reconstructed"][0]["O"])
    hx=np.array([np.cos(proof["chi_end_rad"]),np.sin(proof["chi_end_rad"]),0.])
    road_left=(W1-O1)@hx-(W0-O0)[0]+proof["O_L_heading_integral_end_m"]
    direct=np.array([-(road_left/w[0]["radius"])+phi1-phi0,0.,
             -(p[1,4,0]-X["position_reconstructed"][1]["W"][0])/w[2]["radius"],
             -(p[1,5,0]-X["position_reconstructed"][1]["A"][0])/w[3]["radius"]])
    assert mx(direct-dphase)<1e-12
    assert all(q[0]>0 for q in g["conservative_intervals_mm"])
    feet2=p[:,3];base=ar(X["foot"])
    g2=(base[0,2]-feet2[0,2])*1000
    d2=abs((base[1,0]-base[0,0]))*1000-abs((feet2[1,0]-feet2[0,0]))*1000
    # Both feet have the same signed C1 X reference in the frozen archive.
    improves=[g2,d2,-1000*(Bp[0]-b0[0]),1000*(feet2[0,0]-base[0,0])]
    assert mx(ar(improves)-g["improvements_mm"])<1e-9
    out0=dict(pass_=True,raw_FK_source=str(ROOT/"paraxis_contact_model.py"),max_world_point_discrepancy_m=mx(p-target),
         independent_rods=calc,wheels=whole,body_world_rotvec=world_turn,phase_from_forward_geometry_delta_rad=direct,
         phase_difference_m=mx(direct-dphase)*max(v["radius"] for v in w),four_improvements_mm=improves,
         independent_scope="同一物理目标，原前向闭式和独立几何/相位复代；数学求根0")
    out("D_独立原长度与轮带回代.json",out0)
    return out0

def run():
    r,plan,X,A,B,k,ap,old=inputs()
    f=OUT/"固定目标账.json"
    key=dict(physical_target_count=1,original=X["key"],key=KEY,lambda_target=.1,s=17/1024,contact="K012",
             method="唯一目标解析恢复，有向原两圆根及接触微分方程的Taylor系数；全段无物理点采样")
    if f.exists():assert read(f.name)==key
    else:out(f.name,key)
    restore=endpoint(X,k,plan)
    g,z,edge,ctx,st,feet=assess(r,plan,X,A,B,k,ap,old,restore)
    print("B",g["pass_"],g["improvements_mm"],g["conservative_intervals_mm"],g["issues"],flush=True)
    C=D=None
    if g["pass_"]:
        shapes=D_reassemble(X,k,g,st,g["end_wheels"],restore[0],restore[1],restore[2],restore[5],ctx,z)
        data=lp_problem(st,feet,z,ctx)
        C,D=solve_C_D(data,z,edge,ctx,g,shapes)
        print("CD",C["pass_"],None if D is None else D["pass_"],flush=True)
    r.check()
    ret=lines("求解返回.jsonl");calls=lines("求解调用.jsonl")
    assert len(ret)==len(calls) and [x["call"] for x in calls]==[x["call"] for x in ret]
    pack=dict(A=0,B=0,C=sum(x["pack"]=="C" for x in ret),D=sum(x["pack"]=="D" for x in ret))
    out("执行账与输入终检.json",dict(task=SHA,used=pack,prior=12375,cumulative=12375+len(ret),strict_boxes=0,
         new_physical_targets=1,other_target=0,explicit_midpoint_samples=0,difference_probes=0,
         analytic_ops=dict(closure_endpoint=1,taylor_order=restore[2]["order"],independent_fk=1 if g["pass_"] else 0,
            note="原点系数及唯一端点物理值；原向量重读和零预算矩阵均另列"),
         evidence=dict(endpoint_geometry=g["pass_"],K012_rolling=g["arc"]["pass_"],
                       endpoint_statics=(C is not None and D is not None and C["pass_"] and D["pass_"]),
                       continuous_statics=False),returns=ret,source_files=list(r.data.values()),whole_machine_promotion=0,certificate=1))

if __name__=="__main__":run()

