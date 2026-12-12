"""Audit only the referenced archive and exact approval line."""
import csv, hashlib, io, json, re
from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/"第六轮_任务书待联合审核"
PLAN=BASE/"第六轮_O7P7-N16三轮支撑X终点多窗口灵敏度"
MOVE=BASE/"第六轮_O7P7-N16三轮支撑局部延拓与方向效率"
CO=BASE/"第六轮_O7P7-N16轮式侧足轮共触_零正载交接"
I=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
III=BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
ROOT=BASE.parent.parent
PFX="Paraxis_O7P7-N16三轮支撑X终点完整空间切向能力与平面效率边界对照"
SHA="1A88BBCC71B8FAAABD6D1E64FF9CF06CBD90E51FFCB342047F7ED681A000D815"
SIG_SHA="846FFF36201FEBDC6B5780D4DAD9AC06943F4C07EBDA32503DD7950DB6D942E7"
APPROVAL="38693D5D3A4F195F88B713914EBD2C25D2429A5279D1369D42DDE80C39383ADB"
WHEELS=["WM-L","WA-L","WM-R","WA-R"]
NAMES=[f"{s}_M{i}" for s in "LR" for i in (1,2,3,4)]+[f"{s}_N16_{i}" for s in "LR" for i in (1,2)]
KEEP=[0,2,3]
def a(v):return np.asarray(v,dtype=float)
def mx(v):return float(np.max(abs(np.asarray(v)),initial=0))
def h(b):return hashlib.sha256(b).hexdigest().upper()
def enc(x):
    if isinstance(x,(np.ndarray,np.generic)):return x.tolist()
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x))
def out(n,d):
    (OUT/n).write_text(json.dumps(d,ensure_ascii=False,default=enc,indent=2,allow_nan=False)+"\n",encoding="utf8")
def tab(n,items):
    keys=list(dict.fromkeys(k for r in items for k in r))
    with (OUT/n).open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,keys);w.writeheader()
        for r in items:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=enc) if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in r.items()})

class Archive:
    def __init__(self):
        self.pins={};self.actual={}
    def pin(self,p,fp,src,size=None):
        p=Path(p).resolve()
        if p in self.pins: assert self.pins[p][0]==fp,p
        self.pins[p]=(fp,str(src),size)
    def b(self,p,use):
        p=Path(p).resolve()
        b=p.read_bytes();v=h(b)
        fp,src,size=self.pins.get(p,(None,"现场登记",None))
        assert (fp is None or v==fp) and (size is None or size==len(b)),p
        if p in self.actual:assert self.actual[p]["sha256"]==v
        self.actual[p]=dict(path=str(p),bytes=len(b),sha256=v,expected=fp,source=src,
             uses=sorted(set(self.actual.get(p,{}).get("uses",[])+[use])))
        return b
    def j(self,p,use):return json.loads(self.b(p,use).decode("utf-8-sig"))
    def t(self,p,use):return self.b(p,use).decode("utf-8-sig")
    def verify(self):
        for p,q in self.actual.items():assert h(p.read_bytes())==q["sha256"],p

def preflight():
    r=Archive()
    task=TASKS/(PFX+"_正式执行任务书_v1.0_待三方签批.md")
    sign=TASKS/(PFX+"_v1.0_三方签批记录.md")
    prop=TASKS/(PFX+"_正式研究提案_v1.0_待三方联合审核.md")
    r.pin(task,SHA,sign,11611);r.pin(sign,SIG_SHA,"用户给定记录，执行前读回",1802)
    r.pin(prop,"81B0149E0F62EDFAE036E16EAB4C4F8CBEB92604B60D903CE6BDDD328B362E63",task,7501)
    content=r.t(task,"已签批执行原稿");sg=r.t(sign,"三方签批原件")
    assert SHA in sg and APPROVAL in sg
    p=Path(re.search(r"\]\(([A-Z]:/[^)]+\.jsonl):8910\)",sg)[1])
    from itertools import islice
    with p.open("rb") as f:
        line=next(islice(f,8909,None)).rstrip(b"\r\n")
    assert h(line)==APPROVAL
    z=json.loads(line)
    assert SHA in line.decode("utf8") and "我也同意" in str(z) and "user" in str(z)
    rec=dict(path=str(p),line=8910,bytes=len(line),sha256=h(line),expected=APPROVAL,
             time_Beijing="2026-12-09T11:57:16.236+08:00",scope="仅读取和登记签批所指原行")
    def index(folder,n,expected=None):
        man=folder/"交付_SHA256.json"
        if expected:r.pin(man,expected,"归档清单指纹")
        rows=r.j(man,"上游交付清单")
        assert len(rows)==n
        for key,v in rows.items():
            q=folder/key;r.pin(q,v["sha256"],man,v["bytes"]);r.b(q,"上游逐项归档对照")
    index(PLAN,16)
    index(MOVE,47,"47FC0ECFF36989C749B6289A4E8C25E60D1B202C4C6144DAC7D047B6CFE8F91F")
    prev=r.j(PLAN/"执行账与指纹终检.json","上次调用封账与传递依赖")
    assert prev["cumulative"]==12375 and prev["used"]==dict(A=0,B=0,C=0)
    for row in prev["sources"]:r.pin(Path(row["path"]),row["actual"],PLAN/"执行账与指纹终检.json",row["bytes"])
    for row in prev["sources"]:r.b(Path(row["path"]),"父专项实际读取的传递依赖复核")
    def links(p,txt,n):
        v=[(p.parent/x.strip("<>")).resolve() for x in re.findall(r"\]\((<[^>]+>|[^)]+)\)",txt)]
        assert len(v)==n,(n,v)
        for u in v:r.b(u,"正文唯一链接回查")
        return v
    main=links(task,content,7);proposal=links(prop,r.t(prop,"提案原文"),6)
    b=r.j(MOVE/"X_End_B几何.json","唯一同点几何及物理名称")
    prevB=r.j(PLAN/"B_解析映射及紧约束.json","平面回归 24×3 速度与输出")
    prevC=r.j(PLAN/"C_完整形状消元与见证.json","平面效率基准及误差")
    previousA=r.j(PLAN/"A_原件与同点P回归.json","固定机身、足位参考及窗口")
    assert b["key"]=="X_End" and b["pass_"] and b["parent"]=="X_Half"
    inp=r.j(MOVE/"A_签批回归与路线冻结.json","原 C1 参考与 X 比较向量")
    assert inp["s"]==17/1024
    old=BASE/"第六轮_O7P7-N16三轮支撑左足与足位联合改善方向"
    k=r.j(old/"A_状态与指纹.json","O7P7 尺寸、踝参考及轨距")["frozen_geometry"]
    pp={int(u["id"]):Path(u["path"]) for u in r.j(I/"A0_签批附录34项指纹.json","驱动与足板输入身份")["appendix"]}
    spec={z["side"]:z for z in csv.DictReader(r.t(pp[25],"N16 几何、轴向及装配分支").splitlines()) if z["seed"]=="N16"}
    geo={z["properties"]["physical_leg"]:z for z in r.j(pp[33],"实际 A 板材料轮廓")["features"] if z["properties"].get("profile")=="HPT_slot32"}
    up=TASKS/"Paraxis_O7P7-N16轮式侧足轮共触构型搜索与零载—正载交接_正式执行任务书_v1.0_待三方签批.md"
    root_task_lines=r.t(up,"水平足板、分带接触与原轮模式")
    assert "实际足体保持水平" in root_task_lines and "共用一个转子和轮转角" in root_task_lines
    for fil,use in [(ROOT/"paraxis_stage_b_ankle.py","踝轴序及偏置"),
        (ROOT/"paraxis_contact_model.py","闭环及上部球面运动学"),
        (ROOT/"screen_four_angles.py","上部主动角映射"),
        (III/"phase3.py","轮胎几何接触生成器"),
        (MOVE/"nodes.py","平面冻结量与有限步历史范围"),
        (CO/"co_a.py","历史空间变量和轮地约束"),
        (CO/"co_geom.py","历史平面闭式")]:
        assert fil.resolve() in r.pins,fil
        r.t(fil,use)
    store=r.j(PLAN/"C_X_End归档静力回读.json","上轮原力向量核验基准")
    q0=r.j(MOVE/"X_End_C主配载.json","同点 C 原静力")
    q1=r.j(MOVE/"X_End_D独立复核.json","同点 D 原静力")
    assert len(store)==2
    results=[q0,q1]
    with np.load(io.BytesIO(r.b(MOVE/"X_End_同点矩阵.npz","同点原矩阵"))) as M:
        for s,q in zip(store,results):
            assert q["pass_"] and mx(a(q["whole_witness"]["body"])-b["body"])<1e-12
            raw=r.b(MOVE/q["solver"]["vector"],"同点原始力向量")
            assert h(raw)==s["raw_fingerprint"]
            v=np.load(io.BytesIO(raw))["x"]
            assert mx(M["A"]@v-M["b"])<1e-5 and max(M["U"]@v-M["u"])<1e-7
            assert mx(-(M["axis_map"]@v[:-1]+M["gravity"])-q["signed_torque_Nm"])<1e-6
    r.verify()
    out("A_原件指纹与执行授权.json",dict(task_sha=SHA,task_bytes=11611,sign_sha=SIG_SHA,original_confirmation=rec,
       task_references=main,proposal_references=proposal,site="X_End",s=17/1024,prior=12375,dependencies=list(r.actual.values())))
    return r,b,inp,k,spec,geo,prevB,prevC,previousA,results,up

