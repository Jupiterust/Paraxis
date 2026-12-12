"""Register exact source bytes and assemble frozen data without evaluating a D pose."""
import ast
import csv
import inspect
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

from independent_geometry import Rx,Ry,Z
from meter_d import HERE,OLD,B,sha,parse

OLD_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
B_MANIFEST="99F19C6A696276AB8D6A21F5FAE264A97BC2AC741CDF7CBB90E674F29FB6E066"
D_REVIEW="975FB6C4E92510804684D2CB5C34529A4B08B1588506F874ECEB60633847D107"
POSE_SHA="D8548BB769E0F252657091E9F7A032EACDF96017D3CDA105704491446D79B7C7"
BRANCH_SHA="2D3B909783017D9D6E6541D1DFA1D0C47770BDE101518162A781C042A9BB3866"
ERROR_SOURCE="86F2FDDEB6591032DCA0A46085C0A6173DE8506D78E1AD696C505F44B95DA7F0"
UPPER_BASE=(-70.,65.)


class Source:
    def __init__(self):
        self.ledger={}
        scope=OLD
        manifest=json.loads(self.read(scope/"交付指纹.json",OLD_MANIFEST,"historical source registry"))
        self.original=manifest
        self.index=json.loads(self.read(scope/"A_允许依赖预期索引.json",manifest["A_允许依赖预期索引.json"]["sha256"],"frozen dependencies"))
        self.direct=json.loads(self.read(scope/"A_冻结直接原件.json",manifest["A_冻结直接原件.json"]["sha256"],"signed appendix assignment"))["direct"]
        self.bmanifest=json.loads(self.read(B/"交付指纹.json",B_MANIFEST,"B comparison registry only"))
        self.read(scope/"分析Agent1_B包受监督恢复_独立审核意见_v1.0.md",D_REVIEW,"B closure review")
        for code,path in self.direct.items():
            self.archived(Path(path),"signed appendix "+code)
        assert len(self.direct)==43

    def read(self,p,digest,role):
        p=p.resolve()
        data=p.read_bytes()
        got=sha(data)
        if got!=digest:
            raise ValueError(f"source SHA-256 mismatch: {p}")
        row=self.ledger.setdefault(str(p),dict(bytes=len(data),sha256=got,expected=digest,roles=[]))
        if role not in row["roles"]:
            row["roles"].append(role)
        return data

    def archived(self,p,role):
        p=p.resolve()
        entry=self.index[str(p).casefold()]
        data=self.read(p,entry["sha256"],role)
        if entry.get("size") is not None:
            assert len(data)==entry["size"]
        return data

    def named(self,name,role):
        p,=[Path(x["path"]) for x in self.index.values() if Path(x["path"]).name==name]
        return p,self.archived(p,role)

    def source_json(self,short,role):
        return json.loads(self.archived(Path(self.direct[short]),role))

    def original_json(self,name,role):
        return json.loads(self.read(OLD/name,self.original[name]["sha256"],role))

    def compare_b(self,key):
        name=f"B恢复_{key}_主几何.json"
        return json.loads(self.read(B/name,self.bmanifest[name]["sha256"],"loaded after D raw lock; comparison only"))


def expected_side(standing):
    c,d,p,e=standing
    def cross(a,b):
        return a[0]*b[1]-a[1]*b[0]
    return tuple(np.sign(x) for x in (cross(e,c),cross(p,d),cross(d-c,p-c)))


def base_inputs(src):
    design_spec,blob=src.named("执行登记与输入指纹.json","O7P7 frozen design parameters")
    design=next(r["source_record"] for r in json.loads(blob)["geometries"] if r["id"]=="O7P7")
    branch_path=OLD.parent/"第六轮_O7P7左母起步首分段_闭环装配分支与传力区间证书"/"冻结几何常数与已归档点值.json"
    check=json.loads(src.read(branch_path,BRANCH_SHA,"independent archived leg/chart sides"))
    row=np.array(check["design_row"])
    lengths=np.array(check["design_lengths_m"])
    q=np.deg2rad(row[2:4])
    c,d=np.stack((np.sin(q),-np.cos(q)),axis=-1)*lengths[:2,None]
    e=np.array([0.,-.750])
    p=(1-row[4])*c+row[4]*e
    signs=expected_side((c,d,p,e))
    assert signs[2]==check["p_forward_branch"]
    assert np.max(abs(lengths*1000-np.array(design["params"][:4])))<2e-10
    assert np.max(abs(row[[4,5,6,10,11,12]]-np.array(design["params"][4:])))<1e-12
    assert abs(np.linalg.norm(e-c)-lengths[2])<5e-13 and abs(np.linalg.norm(p-d)-lengths[3])<5e-13
    ddata=dict(lengths=lengths,row=row,track=design["track"],side=signs,radius=row[5]/1000,
               aux_radius=row[11]/1000,wheel_ratio=row[6],caster_offset=row[[10,12]]/1000)
    pose_file=OLD.parent/"第五轮_实体与载荷联合"/"数值研究"/"第五轮_CAD数学姿态交换.json"
    known=json.loads(src.read(pose_file,POSE_SHA,"direct 800_parallel two-side static ankle reference"))
    snap,=[q for q in known["poses"] if q["label"]=="800_parallel"]
    assert known["legs_order"]==["L","R"] and snap["body_center_mm"]==[38.,0.,800.]
    arr=np.array(snap["points_C_D_P_E_W_A_mm"])*1e-3
    cpe=arr[:,3]-arr[:,0]
    cpe/=np.linalg.norm(cpe,axis=1,keepdims=True)
    y=-np.array(snap["leg_plane_normal"])
    rest=np.stack((cpe,y,np.cross(cpe,y)),axis=-1)
    assert np.max(abs(rest@rest.transpose(0,2,1)-np.eye(3)))<2e-12
    a=src.original_json("A_物理键与窗口.json","approved fixed original body/sole key and windows")
    src.original_json("A_角窗来源.json","history of 49/50 and 51 only for F1")
    f0=src.source_json("S13","F0 physical source and signed original comparison")
    f1=src.source_json("S06","F1 archived +16 mm physical source and original comparison")
    np.testing.assert_allclose(f0["x_world_m_rad"],a["pose"],rtol=0,atol=1e-13)
    np.testing.assert_allclose(f1["pose_attempted_m_rad"],a["pose"],rtol=0,atol=1e-13)
    for k,v,w in (("F0",f0["geometry"]["foot_xy_m"],a["kinds"]["F0"]["sole"]),
                  ("F1",f1["target_foot_world_m"],a["kinds"]["F1"]["sole"])):
        v=np.asarray(v);w=np.asarray(w)
        assert v.shape in ((2,2),(2,3)) and np.max(abs(v-w[:,:v.shape[1]]))<1e-12,k
    assert a["kinds"]["F0"]["sole"][1]==[0.,.125,.055] and a["kinds"]["F1"]["sole"][1]==[.016,.125,.050]
    appendix=src.source_json("T15","stage-I frozen original-axis attachment index")["appendix"]
    aps={int(r["id"]):Path(r["path"]) for r in appendix}
    hand=json.loads(src.archived(aps[15],"N16 original feet and native E0 rigid transforms"))
    neutral=hand["paths"]["L"]["selected"][0]
    assert neutral["frame_id"]=="C-L-balanced-2/L/000"
    assert neutral["body_pose_original_m_rad"]==[0.,0.,0.,0.,0.,.8]
    maps=json.loads(src.archived(aps[24],"N16 signed installation map"))["maps"]
    table=list(csv.DictReader(io.StringIO(src.archived(aps[25],"N16 axle, eye, zero and branch rows").decode("utf-8-sig"))))
    material=json.loads(src.archived(aps[33],"A-board retained material perimeter source"))["features"]
    stock_ref=json.loads(src.archived(aps[34],"carrier stock input linkage"))
    stock_path,=[Path(q) for q in stock_ref["inputs"] if q.endswith("AA2_研究外形定义.json")]
    stock=json.loads(src.archived(stock_path,"carrier and CPE proxy stock"))["stock_mm"]
    e0=src.source_json("S14","original bilateral N16 E0 ankle coordinates and sole transform")["geometry"]
    seeds={}
    for i,side in enumerate("LR"):
        sig=1-2*i
        row,=[r for r in table if r["seed"]=="N16" and r["side"]==side]
        v=lambda k:np.array(json.loads(row[k]))
        fix=maps[side]
        g={k:np.array(fix[k]) for k in ("u","aw","nw","oC","R_native_to_comp")}
        g["rail"]=[(tag,np.array(point),np.array(ax),lo,hi,rr,ri) for tag,point,ax,lo,hi,rr,ri in fix["rail"]]
        g.update(side=side,seed="N16",a=v("crank_axes_math"),o=v("drive_station_midpoints_m"),
                 physical_outward=v("physical_drive_axis"),axis_sign=v("theta_to_physical_sign"),F=v("fixed_F_comp_m"),
                 branch=v("E0_branch"),L=v("L_eye_mm")*1e-3,rho_m=float(row["crank_R_mm"])*1e-3,
                 e=v("output_crank_eye_E0_m")-v("drive_station_midpoints_m"),stock=stock,
                 width_mm=float(row["width_mm"]),h_mm=float(row["normal_offset_mm"]))
        g["center"]=np.mean(g["o"],axis=0)
        g["v"]=np.cross(g["a"],g["e"])
        orig=neutral["actual"][side]
        flat=np.asarray(orig["footplate"]["R_world_from_local"])
        heel=np.asarray(orig["footplate"]["origin_world_m"])
        r,p,yaw=np.deg2rad(neutral["paired_ankle_local_deg"][i])
        assert abs(r)<1e-10 and abs(yaw)<1e-10
        assert np.max(abs(flat-np.asarray(e0["foot_R"])[i]))<1e-12
        g["e0_q"]=np.asarray(e0["feet"][i]["q"])
        assert np.max(abs(g["e0_q"]-[p,sig*r]))<1e-12
        anchor=heel+flat@(.014*(Z-Rx(r)@Z))
        world_cpe=flat@Rx(r)@Ry(p)
        raw_joints=orig["joints_world_m"]
        g["neutral_joints"]={k:world_cpe.T@(np.asarray(point)-anchor) for k,point in
                             dict(raw_joints,O=orig["ball_center_world_m"]).items()}
        assert np.max(abs(np.asarray(raw_joints["E"])-anchor))<1e-7
        e0_eyes=v("plate_eyes_comp_m")
        computed_sole=(Ry(p)@e0_eyes.T-.014*Z[:,None]).T@Rx(-r).T+.014*Z
        model_eyes=np.array([[0.,sig*.03,-.03],[0.,-sig*.03,-.03]])
        assert np.max(abs(computed_sole-model_eyes))<1e-10
        g["sole_points"]=model_eyes
        assert np.max(abs(np.linalg.norm(e0_eyes-g["o"]-g["e"],axis=1)-g["L"]))<1e-10
        assert np.array_equal(np.sign(np.einsum("ij,ij->i",g["v"],e0_eyes-g["o"])),g["branch"])
        assert np.max(abs(np.einsum("ij,ij->i",g["a"],g["physical_outward"])-g["axis_sign"]))<1e-12
        assert abs((g["F"]-g["oC"])@g["R_native_to_comp"][:,2]-.229)<1e-11
        poly,=[x["geometry"]["coordinates"][0][:-1] for x in material if
               x["properties"].get("profile")=="HPT_slot32" and x["properties"].get("physical_leg")==side]
        g["board_poly_m"]=np.array(poly)*.001
        seeds[side]=g
    return dict(design=ddata,rest=rest,anchors=a,seeds=seeds,
                reference={"F0":f0,"F1":f1},geometry_seed_file=str(design_spec),
                branch_sources=[str(branch_path),str(pose_file)])


def functions_only(source,path,names,env):
    t=ast.parse(source,filename=str(path))
    f=[n for n in t.body if isinstance(n,ast.FunctionDef) and n.name in names]
    if {n.name for n in f}!=set(names) or any(n.decorator_list for n in f):
        raise ValueError("trusted proxy function shape changed")
    module=ast.Module(body=f,type_ignores=[])
    exec(compile(module,str(path),"exec"),env)


def proxy_functions(src):
    import math
    env=dict(np=np,math=math,Rotation=Rotation,EX=np.eye(3)[0],EY=np.eye(3)[1],EZ=Z,
             MIR=np.diag([1.,-1.,1.]),H=.014,Z=.014*Z)
    p,b=src.named("differential.py","shared stateless SDF and original pin E0 coordinate helpers")
    functions_only(b,p,("unit","rx","ry","coordinates","points","pair_distance","cylinder_sdf"),env)
    p,b=src.named("cross_geometry.py","shared frozen convex proxy helpers")
    functions_only(b,p,("overlap_radial","without_inner","projection","xy_polygon_sdf","extrude_sdf","box_sdf"),env)
    p,b=src.named("cpe_drive.py","shared frozen component envelopes and exactly-1025 sampler")
    functions_only(b,p,("obstacle_list","min_witness","pins","geometry"),env)
    if inspect.signature(env["geometry"]).parameters["n"].default !=1025:
        raise ValueError("unexpected frozen proxy sampling")
    env_err=dict(np=np,math=math)
    raw=src.read(B/"closed_error.py",ERROR_SOURCE,"common local error-envelope formula applied to freshly reconstructed D points")
    functions_only(raw,B/"closed_error.py",("bounds",),env_err)
    return env["geometry"],env["pins"],env_err["bounds"]
