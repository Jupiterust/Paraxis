"""Read and fingerprint the signed data without importing historical execution code."""
import csv
import hashlib
import json
from pathlib import Path
import re

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
SOURCE = BASE/"第六轮_O7P7-N16轮式侧足轮共触_零正载交接"
TASKS = BASE/"第六轮_任务书待联合审核"
III = BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
II = BASE/"第六轮_O7P7-N16单足支撑十二轴力矩可行域_阶段II"
I = BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
SEAL = "E756BB1E33EF6424F0B8D773FC8DB4B919303E4AAB05B159082FE89FCB1E5D53"
MANIFEST = "ECC16EE9B97E7C7166BC238A262A42D822A678EDFCDF417A4B60996D1619823D"
PREFIX = "Paraxis_O7P7-N16三轮支撑下左足净空与双足相对纵向偏差联合改善方向"

def h(data):
    return hashlib.sha256(data).hexdigest().upper()

def output(name, data):
    def val(x):
        return x.tolist()
    (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False,default=val)+"\n",encoding="utf8")

def table(name, data):
    fields=list(dict.fromkeys(key for row in data for key in row))
    with (OUT/name).open("w",newline="",encoding="utf-8-sig") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for row in data:
            writer.writerow({k:json.dumps(v,ensure_ascii=False,default=lambda x:x.tolist()) if isinstance(v,(dict,list,tuple)) or getattr(v,"ndim",0)>0 else v for k,v in row.items()})

class Reader:
    def __init__(self):
        self.expected={}
        self.actual={}
    def pin(self,path,digest,where,size=None):
        location=Path(path).resolve()
        if location in self.expected:
            assert self.expected[location][0]==digest.upper(), location
        self.expected[location]=(digest.upper(),str(where),size)
    def read(self,path):
        location=Path(path).resolve()
        data=location.read_bytes()
        actual=h(data)
        if location in self.expected:
            expected,origin,size=self.expected[location]
            assert actual==expected and (size is None or len(data)==size),location
        else:
            expected,origin,size=None,"本次登记",None
        self.actual[location]=dict(path=str(location),expected=expected,origin=origin,bytes=len(data),sha256=actual)
        return data
    def text(self,path):
        return self.read(path).decode("utf-8-sig")
    def json(self,path):
        return json.loads(self.text(path))
    def jsonl(self,path):
        return [json.loads(v) for v in self.text(path).splitlines()]
    def finish(self):
        for p, rec in self.actual.items():
            assert h(p.read_bytes())==rec["sha256"],p

def preflight():
    r=Reader()
    task=TASKS/(PREFIX+"_正式执行任务书_v1.0_待三方签批.md")
    sign=TASKS/(PREFIX+"_v1.0_三方签批记录.md")
    archive=TASKS/"Paraxis_O7P7-N16轮式侧足轮共触专项_v1.0_三方正式结项归档记录.md"
    r.pin(task,SEAL,sign,13538)
    raw=r.text(task)
    assert SEAL in r.text(sign)
    assert MANIFEST in r.text(archive)
    manifest=SOURCE/"交付_SHA256.json"
    r.pin(manifest,MANIFEST,archive)
    for file, item in r.json(manifest).items():
        p=SOURCE/file
        r.pin(p,item["sha256"],manifest,item["bytes"])
        r.read(p)
    prior=r.json(SOURCE/"原件终检与实际读取.json")
    for k in prior["actual"]:
        r.pin(k["path"],k["actual"],SOURCE/"原件终检与实际读取.json",k.get("bytes"))
    idx=III/"交付_SHA256.json"
    r.pin(idx,"BD63CB1CC4413B45D878AA07A0359CED2AE2D90637E48697759F534135D8D9E6","阶段III正式归档指纹，由上轮前置核验继承")
    for file,item in r.json(idx).items():
        r.pin(III/file,item["sha256"],idx,item["bytes"])
    prop=TASKS/(PREFIX+"研究提案_v1.0_待三方联合审核.md")
    r.pin(prop,"8B70476ED81CC4CCAB6A19499F8BCC55D1AF537C00B3908B0C85DC029D44D5D9",task,8961)
    for link in re.findall(r"\]\((<[^>]+>|[^)]+)\)",raw):
        r.read(TASKS/link.strip("<>"))
    inp=r.json(SOURCE/"联合审核机读.json")
    calls=r.jsonl(SOURCE/"调用.jsonl")
    end=r.jsonl(SOURCE/"返回.jsonl")
    assert inp["cumulative"]==12365 and inp["used"]==len(calls)==len(end)==8
    for index,(a,b) in enumerate(zip(calls,end),1):
        assert (a["id"],a["key"],a["bucket"])==(index,b["key"],b["bucket"]) and b["id"]==index and b["status"]==0
    assert inp["audit"]["actual_calls_by_bucket"]==dict(B4=0,B3=6,C4=0,C3=0,D0=0,D4=0,D3=2)
    return r,dict(task_SHA256=SEAL,task_bytes=13538,manifest_SHA256=MANIFEST,source_files=45,
        prior=12365,prior_project_calls=8,prior_closed_unused=152,excluded_explicit_diagnostics=30,
        A_calls=0,B_calls=0,C_calls=0,new_poses=0,new_explicit_geometry_trials=0,numerical_difference_probes=0,
        root_calls=0,load_calls=0,interval_boxes=0,optimizations=0,mass_replay=0,cumulative=12365,certificate=1,promotions=0)

def sources(r):
    anchors=r.json(SOURCE/"A_两锚点原姿态载荷相位.json")
    old_matrices=r.json(SOURCE/"A_速度矩阵与卸轮条件.json")
    coarse=r.json(SOURCE/"B3_三轮初筛与卸载锚点.json")
    walk=r.json(SOURCE/"BCD_三轮降足有限接续与复核.json")
    ep=r.json(III/"A_450端点原键重建.json")
    frame80=r.json(II/"同帧见证"/"C_L_接续_80.json")
    appendices={int(v["id"]):v for v in r.json(I/"A0_签批附录34项指纹.json")["appendix"]}
    profile=r.json(appendices[33]["path"])
    parameters=list(csv.DictReader(r.text(appendices[25]["path"]).splitlines()))
    for p in (III/"phase3.py",III/"phase3_route.py",SOURCE/"co_a.py",SOURCE/"co_geom.py",
              BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"/"n16_model.py",
              BASE/"第六轮_O7P7双电机并联差动主动足踝候选"/"differential.py",
              BASE.parent.parent/"paraxis_contact_model.py",BASE.parent.parent/"paraxis_stage_b_ankle.py",
              BASE.parent.parent/"screen_four_angles.py",BASE.parent.parent/"search_footwheel.py"):
        assert p.resolve() in r.expected,p
        r.read(p)
    profiles={f["properties"]["physical_leg"]:
        dict(xy=f["geometry"]["coordinates"][0][:-1],z=f["properties"]["z_contact_mm"])
        for f in profile["features"] if f["properties"].get("profile")=="HPT_slot32"}
    geom_rows=[]
    for i in range(2):
        a=anchors[i]
        w=coarse["release"][i]["zero_load"]
        ref_geom=walk["probes"][3]
        row=dict(row=i+1,s=a["s"],seed=a["key"],key=w["key"],body=a["pose"],wheels=a["wheel"],
                 sole_xyz=[a["wheel"][k]["sole_world_m"] for k in (0,2)],g_foot=a["foot_gap_m"],
                 raw_matrix=next(v for v in old_matrices[i]["release"] if v["route"]=="WA-L"),
                 phase=a["phase_rad"],theta=ep["theta_deg"],geom=None,
                 source="A_两锚点原姿态载荷相位.json；B3_三轮初筛与卸载锚点.json/release/"+str(i))
        geom_rows.append(row)
    for i,q in enumerate(walk["probes"][:4]):
        assert q["static"]["pass_"] and q["s"]==[1/256,1/128,3/256,17/1024][i]
        geom_rows.append(dict(row=i+3,seed="A_C_450",key=q["static"]["key"],phase=q["phase_from_start"],theta=q["geom"]["theta"],
                              raw_matrix=None,source=f"BCD_三轮降足有限接续与复核.json/probes/{i}",**q))
    for i,k in enumerate((1,0)):
        q=coarse["coarse"][k]["nodes"][2]
        assert q["s"]==1/16 and q["issues"]==["原参考姿态或足位越绝对窗"] and "static" not in q
        geom_rows.append(dict(row=i+7,key=f"正式粗站_seed{k}_1/16",phase=None,theta=q["geom"]["theta"],raw_matrix=None,
                              source=f"B3_三轮初筛与卸载锚点.json/coarse/{k}/nodes/2",**q))
    assert len(geom_rows)==8
    checks={1:walk["D_zero"]["key"],6:walk["D"][0]["replay"]["key"]}
    loads={}
    for row in geom_rows[:6]:
        i=row["row"]
        loads[i]=[r.json(SOURCE/"同帧"/(name+".json")) for name in (row["key"],*([checks[i]] if i in checks else []))]
    return geom_rows, loads, anchors, ep, frame80, profiles, {q["side"]:q for q in parameters if q["seed"]=="N16"}

