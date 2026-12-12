"""Read signed frozen inputs; import no historical top-level geometry or optimizer."""
import ast
import csv
import io
import math
import sys
from types import ModuleType,SimpleNamespace
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from meter_lp import HERE,OLD,F0,F1,AUTH,SIGN,sha,hashbytes,read

BASELINE="911D30D9EBBA2B22387660A9E1D07593DA47EA194DE62588A64D60E819CD1B55"
F1_MANIFEST="7AECD3459B90C3D5A0F456F0A8AF4E9613F694DEB889D0EC1A75A6578E4452B4"
F0_VERDICT="4FFE4426DF78E44C917AF9B31CC0ED4A259243DBE310CBAB69473547BB44EB12"
F1_VERDICT="C76056C5326C082D4F455D1352F2319E0217EC1E55475AA52DAAC0BF1A8B5171"
OLD_MF="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
REVIEW="6D0F720BCEDF2A9E6E5D7B9261780541CE0EF864A3C0579D07B39AC4C79C236F"
ANA_SHA="024F289D879C15EB074F7D26CC2226F2FB7F756FCB74DFD1821EDB5A3279BE27"
CIRCLE_SHA="B9DF45DCAED02098BA00347F451323F3137F4E762097C19A9FC3300DC8CB8F4B"

class Files:
    def __init__(self):
        self.actual={}
        self.read(OLD/"51组_F1双足定姿准静态接载_四槽JP原始执行授权登记.md",AUTH,"JP authorization")
        self.read(OLD/"分析Agent1_D-F1独立几何结项与51组静力放行意见_v1.0.md",REVIEW,"independent D review")
        self.old=self.js(OLD/"交付指纹.json",OLD_MF,"original source registry")
        self.idx=self.js(OLD/"A_允许依赖预期索引.json",self.old["A_允许依赖预期索引.json"]["sha256"],"frozen transitives")
        self.direct=self.js(OLD/"A_冻结直接原件.json",self.old["A_冻结直接原件.json"]["sha256"],"signed 43 direct keys")["direct"]
        for k,p in self.direct.items():
            self.archived(Path(p),k)
        task,=(OLD.parent/"第六轮_任务书待联合审核").glob("*W0主动轴角窗敏感性*右足纵向落点可行域*A-D正式执行任务书*v1.0*待三方签批.md")
        self.read(task,SIGN,"signed A–D task")
        self.read(F0/"D-F0_独核裁定.json",F0_VERDICT,"common F0 clearance")
        self.read(F1/"D-F1_独核裁定.json",F1_VERDICT,"F1 accepted D independent geometry")
        self.read(F1/"D-F1原预留槽持久流水.jsonl",BASELINE,"prior ledger")
        self.f1mf=self.js(F1/"交付指纹.json",F1_MANIFEST,"F1 calculation manifest")

    def read(self,p,h,reason):
        p=p.resolve();b=p.read_bytes()
        actual=hashbytes(b)
        if actual!=h:raise ValueError(f"frozen input fingerprint mismatch {p}")
        v=self.actual.setdefault(str(p),dict(bytes=len(b),sha256=actual,expected=h,purpose=[]))
        if reason not in v["purpose"]:v["purpose"].append(reason)
        return b

    def js(self,p,h,reason):
        import json
        return json.loads(self.read(p,h,reason))

    def archived(self,p,reason):
        e=self.idx[str(p.resolve()).casefold()]
        b=self.read(p,e["sha256"],reason)
        if e.get("size") is not None:assert len(b)==e["size"]
        return b

    def named(self,name,reason):
        q,=[Path(x["path"]) for x in self.idx.values() if Path(x["path"]).name==name]
        return q,self.archived(q,reason)

    def f1(self,name,reason):
        return self.js(F1/name,self.f1mf[name]["sha256"],reason)


def procedures(raw,path,names,env):
    tree=ast.parse(raw,filename=str(path))
    defs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert set(names)=={n.name for n in defs} and not any(n.decorator_list for n in defs)
    exec(compile(ast.Module(body=defs,type_ignores=[]),str(path),"exec"),env)


def geometry_helpers(src):
    repair=OLD/"解析雅可比与底层计量补正_待三方审核"
    p=repair/"analytic_state.py"
    analog=ModuleType("_accepted_analytic_w0")
    sys.modules[analog.__name__]=analog
    exec(compile(src.read(p,ANA_SHA,"approved analytic derivative at fixed archived F1"),str(p),"exec"),
         analog.__dict__)
    p=repair/"synthetic_cases.py"
    env=dict(np=np,math=math)
    procedures(src.read(p,CIRCLE_SHA,"explicit-circle derivative, with no synthetic fixture loaded"),
               p,("circle_differential",),env)
    p,source=src.named("differential.py","fixed angle N16 forward attachment and independent transmission arithmetic")
    slots=dict(np=np,math=math,Rotation=Rotation,EX=np.eye(3)[0],EY=np.eye(3)[1],EZ=np.eye(3)[2],Z=np.array([0.,0.,.014]))
    procedures(source,p,("rx","ry","coordinates","points","physical_coords","independent"),slots)
    p,source=src.named("n16_model.py","fixed signed O1 O2 F E wrench and two rod force audit")
    sec=dict(np=np,G=9.81,df=SimpleNamespace(**slots))
    procedures(source,p,("axis_support","ankle_independent","local_derivative"),sec)
    p,source=src.named("hp_load.py","original A-slot finite-area clipping and centroid rule")
    cells=dict(np=np)
    procedures(source,p,("clip","area_xy"),cells)
    for name,reason in (("r62_model.py","frozen world octagonal friction, material and CoP rows"),
                        ("center_core.py","frozen eight motor locations, battery and chassis rule"),
                        ("real_model.py","frozen AA2 part hosts and signed mass offsets"),
                        ("phase2_a.py","independent wrench-to-effort mapping basis"),
                        ("paraxis_contact_model.py","frozen lower link gravity and weight densities")):
        src.named(name,reason)
    return analog,env["circle_differential"],SimpleNamespace(**slots),SimpleNamespace(**sec),SimpleNamespace(**cells)


def static_inputs(src):
    import json
    raw=src.f1("D-F1_独立原始几何.json","only accepted F1 raw geometry, no position evaluation")
    result=src.f1("D-F1_独核裁定.json","F1 in 51 window and strictly airborne wheels")
    prior=src.f1("D原生输入与入口验收.json","original frozen attachment and geometry parameters")
    assert raw["physical_key"]=="D-F1" and not raw["synthetic"] and result["passed"]
    assert result["raw_sha256"]==src.f1mf["D-F1_独立原始几何.json"]["sha256"]
    assert result["axis_margin"]["51"]["min_interval"][0]>0 and result["min_wheel_gap_lower_m"]>0.
    f0=read(F0/"D-F0_独核裁定.json")
    assert f0["passed"] and result["F0_identity"]["D_F0_verdict_sha256"]==F0_VERDICT
    assert np.array_equal(raw["footprint_world"],[[0.,-.125,.05],[.016,.125,.05]])
    assert np.array_equal(raw["foot_plate_R"],np.broadcast_to(np.eye(3),(2,3,3)))
    assert np.array_equal(raw["original_body"],prior["input_data"]["anchors"]["pose"])
    phases=raw["twelve_axis_deg"][:8]
    assert max(abs(np.array(phases)))<51
    p,b=src.named("CAD电机中心映射.json","eight fixed .780 kg motor placement")
    motors=json.loads(b)["motors"]
    p,b=src.named("项目签批_冻结候选与运行登记.json","retained AA2 distributed parts excluding replaced drive/reduction/flanges")
    aa2,=[x for x in json.loads(b)["candidates"] if x["id"]=="AA2"]
    p,b=src.named("HP_板件变化与质量对照.csv","A plate finite material centroid change")
    a_row,=[r for r in csv.DictReader(io.StringIO(b.decode("utf-8-sig"))) if r["profile"]=="HPT_slot32"]
    delta=np.array(json.loads(a_row["CAD_local_CoM_delta_mm"]))/1e3
    assert abs(delta[0]*1000-2.949308755760377)<1e-9 and max(abs(delta[1:]))<1e-14
    # Frozen model uses the measured x shift and declares lateral/vertical change 0.
    delta[1:]=0.
    return dict(raw=raw,result=result,seed=prior["input_data"]["seeds"],
                design=prior["input_data"]["design"],motor_centers=motors,aa2=aa2["parts"],
                plate_cg_shift=delta,raw_sha=result["raw_sha256"],pose_key="A/F1/+16mm/W0/51")
