"""Fingerprinted import and primitive backstop for the restored research entry."""
from importlib.abc import MetaPathFinder, Loader
from importlib.util import spec_from_file_location
import importlib
import ast
import json
import pickle
from pathlib import Path
import sys

import numpy as np

from inventory import HERE, OLD, read, records, sha, event
from recovery_gate import AUTH, Rejected
sys.path[:0] = [str(HERE.parent), str(OLD)]
from import_fence import checked_ankle_source
from guarded_adapter import Adapter, target_fingerprint

ANCHORS = {
    "geom_common.py":"30458C8D4A757976A3FA2BF270C68B2157385F76AE66AEAE87A02B2BD654AEDB",
    "legacy.py":"FAFE1FBF8DBCC8974A5ACB8C971DB400855AE011CB63EBE85E0719F26EAFF2D8",
    "交付指纹.json":"B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09",
}
REST_SHA="09C52BBC72B3732C2BC4ED00B18FB1BB9DD405F435424A6AB59E6A28148E645A"
REPAIR_SHA="82863870A3950517B66E5A93FDC0A2D295F033122E3806319E40A85DD6694DEA"
BLOCK = {
    ("paraxis_contact_model.py","leg_geometry"):"lower_closed",
    ("search_footwheel.py","inverse"):"planar_inverse",
    ("differential.py","inverse"):"n16_inverse",
    ("cpe_drive.py","geometry"):"n16_proxy",
    ("paraxis_stage_b_geometry.py","geometry"):None,
    ("paraxis_stage_b_geometry.py","state"):None,
    ("paraxis_round4_support.py","static_state"):None,
    ("paraxis_audit_paths.py","distance_components"):None,
    ("r62_detailed.py","best_yaw_twists"):None,
}


class RuntimeGuard:
    def __init__(self):
        self.slot = None
        self.entered = {}
    def trace(self, frame, event_name, arg):
        if event_name != "call":
            return
        code=frame.f_code
        fn=code.co_filename.rsplit("\\",1)[-1].rsplit("/",1)[-1]
        route=(fn,code.co_name)
        if route not in BLOCK:
            return
        expected=BLOCK[route]
        if expected is None or self.slot is None or not self.slot.live or self.slot.live[-1]!=expected:
            event("reject",issue="unreserved original primitive",module=fn,function=code.co_name,
                  expected_kind=expected)
            raise Rejected(f"unreserved primitive: {route}")
        self.entered[expected]=self.entered.get(expected,0)+1


class RestLoader(MetaPathFinder, Loader):
    name="paraxis_stage_b_ankle"
    def __init__(self, p, expected, cert, verify):
        self.p=p; self.expected=expected; self.cert=cert; self.verify=verify; self.loaded=0
    def with_base(self,p,expected,row):
        self.base_path=p
        self.base_sha=expected
        self.base_row=row
        self.base_loaded=0
        return self

    def find_spec(self, fullname, path=None, target=None):
        if fullname=="paraxis_staged_paths":
            return spec_from_file_location(fullname,self.base_path,loader=self)
        if fullname==self.name:
            return spec_from_file_location(fullname,self.p,loader=self)
        return None
    def create_module(self,spec):
        return None
    def exec_module(self,mod):
        if mod.__name__=="paraxis_staged_paths":
            if self.base_loaded:
                raise Rejected("duplicate frozen N0372 base import")
            self.verify(self.base_path)
            raw=self.base_path.read_bytes()
            if sha(raw)!=self.base_sha:
                raise Rejected("legacy base initialization source differs")
            tree=ast.parse(raw,filename=str(self.base_path))
            line,=[a for a in tree.body if isinstance(a,ast.Assign) and len(a.targets)==1
                   and isinstance(a.targets[0],ast.Name) and a.targets[0].id=="d"]
            if ast.dump(line.value)!=ast.dump(ast.parse("s.f.designs()['N0372']",mode="eval").body):
                raise Rejected("legacy N0372 initialization is unrecognized")
            line.value=ast.copy_location(ast.parse("s.m.Design('N0372',np.array(_archived_N0372_row))",mode="eval").body,line.value)
            mod.__dict__["_archived_N0372_row"]=tuple(self.base_row)
            exec(compile(ast.fix_missing_locations(tree),str(self.base_path),"exec"),mod.__dict__)
            if not np.array_equal(mod.d.row,self.base_row):
                raise Rejected("frozen N0372 initialization row changed")
            self.base_loaded+=1
            return
        if self.loaded:
            raise Rejected("archived ankle imported more than once")
        self.verify(self.p)
        code, rest=checked_ankle_source(self.p,self.expected,self.cert["rest"],self.cert["exact_payload_sha256"])
        mod.__dict__["_verified_rest_array"]=rest
        exec(code,mod.__dict__)
        self.loaded+=1
        assert np.array_equal(mod.REST,rest)
        assert abs(mod.SPRING.stiffness-self.cert["spring_397_coefficients"][0])<1e-14
        assert abs(mod.SPRING.rest-self.cert["spring_bias_div_stiffness"])<1e-14
        assert np.array_equal(mod.STANCE,self.cert["seed"])


def load(frozen_context_sha=None):
    runtime=RuntimeGuard()
    read(HERE.parent/"三方裁定_B包恢复范围与JP原始授权登记_v1.0.md",AUTH)
    old={k:read(OLD/k,h) for k,h in ANCHORS.items()}
    m=old["交付指纹.json"]
    for name in ("supervisor.py","meter.py","A_冻结直接原件.json","A_允许依赖预期索引.json","A_物理键与窗口.json"):
        read(OLD/name,m[name]["sha256"])
    direct=read(OLD/"A_冻结直接原件.json",m["A_冻结直接原件.json"]["sha256"])["direct"]
    index=read(OLD/"A_允许依赖预期索引.json",m["A_允许依赖预期索引.json"]["sha256"])
    for p in direct.values():
        p=Path(p)
        registered=index[str(p.resolve()).casefold()]
        blob=p.read_bytes()
        if sha(blob)!=registered["sha256"] or len(blob)!=registered["size"]:
            raise Rejected(f"signed appendix source mismatch {p}")
        records[str(p)]=dict(bytes=len(blob),expected_sha256=registered["sha256"],observed_sha256=sha(blob))
    rm=read(HERE.parent/"补正交付指纹.json",REPAIR_SHA)
    for name in ("guarded_adapter.py","analytic_state.py","bottom_meter.py","import_fence.py"):
        read(HERE.parent/name,rm[name]["sha256"])
    cert=read(HERE/"REST双侧冻结基准.json",REST_SHA)
    raw_pool=next(q for q in index.values() if Path(q["path"]).name=="几何与快速力矩筛选.json")
    nominal,=[r["row"] for r in read(Path(raw_pool["path"]),raw_pool["sha256"]) if r["name"]=="N0372"]
    archived_hash="5FFC99FB066CCEEB4B47B4261F4ED465B3D1D3AB1695B1E83EF022329FDFE6AB"
    historical=OLD.parent/"第五轮_阶段B数学与实体准备"/"B2_约束消融与候选评估.json"
    base_row,=[r["row"] for r in read(historical,archived_hash)["compared"] if r["id"]=="N0372"]
    if (len(nominal)!=len(base_row) or base_row[7]!=450. or
            any(a!=b for i,(a,b) in enumerate(zip(nominal,base_row)) if i not in (7,13,14))):
        raise Rejected("frozen corrected N0372 row disagrees with original mechanical fields")
    base_path=next((Path(q["path"]),q["sha256"]) for q in index.values()
                   if Path(q["path"]).name=="paraxis_staged_paths.py")
    ankle=next((Path(q["path"]),q["sha256"]) for q in index.values()
               if Path(q["path"]).name=="paraxis_stage_b_ankle.py")
    sys.setprofile(runtime.trace)
    try:
        import meter
        meter.log=event
        # Direct reads in geom_common use the old BASE. Its write helper is deliberately disabled.
        meter.write=lambda *a,**kw: (_ for _ in ()).throw(Rejected("old directory is read-only"))
        import legacy
        fence=RestLoader(*ankle,cert,legacy.verify).with_base(*base_path,base_row)
        meta_before=tuple(sys.meta_path)
        sys.meta_path.insert(0,fence)
        try:
            import geom_common
            if frozen_context_sha is None:
                p,r,version,ctx=geom_common.recovery()
            else:
                active=legacy.load_named("active_geometry",direct["S09"])
                legacy.load_named("old_f_ctx",direct["T04"])
                p,r,version=legacy.module()
                active.use_active_model(p)
                # Snapshot written in this fixed directory by the fingerprinted zero-geometry import pass.
                ctx=pickle.loads(read(HERE/"B共同E0接口缓存.bin",frozen_context_sha))
        finally:
            sys.meta_path[:]=meta_before
        assert fence.loaded==1 and fence.base_loaded==1 and not runtime.entered
        ankle_mod=sys.modules[fence.name]
        assert np.array_equal(ankle_mod.REST,np.asarray(cert["rest"]))
        for expected in cert["legacy_pose_files"]:
            assert str(Path(expected).resolve()).casefold() in legacy.TRACE
        detail=p.m.hp.u.c.d
        geo=detail.m.geo
        contact=geo.lat.s.m
        assert detail.m.ankle is ankle_mod
        assert geo.support.s.m is contact and geo.audit3.m is contact
        assert p.m.df is sys.modules["differential"] and p.m.cd is sys.modules["cpe_drive"]
        assert detail.best_yaw_twists.__code__.co_filename==direct["S09"]
        anchors=geom_common.A
        phase=np.asarray(contact.PHASE)
        context=dict(p=p,r=r,v=version,ctx=ctx,geo=geo,contact=contact,rest=ankle_mod.REST,
                     phase=phase,detail=detail,geom_common=geom_common,anchors=anchors,
                     trace=legacy.TRACE,direct_count=len(direct),guard=runtime,
                     aliases={"lower":contact.leg_geometry.__module__, "tip_inverse":geo.lat.k.inverse.__module__,
                          "proxy":p.m.cd.geometry.__module__, "crank":p.m.df.inverse.__module__,
                          "active_yaw":detail.best_yaw_twists.__code__.co_filename,
                          "stance_geometry":detail.m.stance_geometry.__module__,
                          "ankle":ankle_mod.__file__,"rest_loaded":fence.loaded,"archived_base_loaded":fence.base_loaded})
        return context
    finally:
        sys.setprofile(None)


def make_adapter(context,slot,body,feet,orientation):
    p=context["p"]
    return Adapter(slot,context["contact"],context["geo"],p.m.df,p.m.cd,
                   ((60.,50.),(65.,45.)),context["phase"],body,feet,orientation,context["rest"])
