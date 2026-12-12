"""Fingerprint and lock the single approved target before geometric evaluation."""
import csv, hashlib, io, json, os, re, sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/"第六轮_任务书待联合审核"
D=BASE/"第六轮_O7P7-N16三轮支撑左足与足位联合改善方向"
W=BASE/"第六轮_O7P7-N16轮式侧足轮共触_零正载交接"
III=BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
I=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
PREFIX="Paraxis_O7P7-N16第6行三轮支撑原窗内单步联合改善验证"
SEAL="F1FAD6C68DE20F95446CD2D4470CB3063D47AB750886F54D1FECBC710C0C8A32"
KEY="ROW6_C1_17-1024_半机身X线性步"

def sha(data):return hashlib.sha256(data).hexdigest().upper()
def val(v):
    if isinstance(v,(np.ndarray,np.generic)):return v.tolist()
    if isinstance(v,Path):return str(v)
    raise TypeError(type(v))
def save(n,content): (OUT/n).write_text(json.dumps(content,ensure_ascii=False,indent=2,allow_nan=False,default=val)+"\n",encoding="utf8")
def read(n): return json.loads((OUT/n).read_text(encoding="utf-8-sig"))
def mx(v):return float(np.max(np.abs(v),initial=0.))
def vec(x):return np.asarray(x,dtype=float)
def seal_manifest(r,path,digest,source,read_children):
    r.pin(path,digest,source)
    for name,info in r.j(path).items():
        p=path.parent/name
        r.pin(p,info["sha256"],path,info["bytes"])
        if read_children:r.b(p)

class Reader:
    def __init__(self):
        self.pins={}
        self.actual={}
        self.trace=set()
    def pin(self,path,fingerprint,src,size=None):
        p=Path(path).resolve()
        if p in self.pins:
            assert self.pins[p][0]==fingerprint.upper(),p
        self.pins[p]=(fingerprint.upper(),str(src),size)
    def b(self,path):
        p=Path(path).resolve()
        b=p.read_bytes()
        hash_=sha(b)
        if p in self.pins:
            expected,src,length=self.pins[p]
            assert hash_==expected and (length is None or length==len(b)),(str(p),hash_,expected)
        else:expected,src=None,"当次只读登记"
        self.actual[p]=dict(path=str(p),expected=expected,actual=hash_,bytes=len(b),basis=src)
        return b
    def t(self,p):return self.b(p).decode("utf-8-sig")
    def j(self,p):return json.loads(self.t(p))
    def lines(self,p):return [json.loads(k) for k in self.t(p).splitlines()]
    def csv(self,p):return list(csv.DictReader(self.t(p).splitlines()))
    def attach(self):
        project=BASE.parent.parent.resolve()
        busy=set()
        def audit(event,args):
            if event!="open" or not isinstance(args[0],(str,bytes)):return
            p=Path(os.fsdecode(args[0]))
            if not p.is_absolute():return
            if not p.is_relative_to(project) or p.is_relative_to(OUT):return
            if isinstance(args[1],str) and any(c in args[1] for c in "wax+"):
                raise RuntimeError("Historical write blocked: "+str(p))
            if p.is_file():
                if p not in self.pins and p not in self.actual:raise RuntimeError("Unexpected input: "+str(p))
                self.trace.add(p)
                if p not in self.actual and p not in busy:
                    busy.add(p)
                    try:self.b(p)
                    finally:busy.remove(p)
        sys.addaudithook(audit)
    def finish(self):
        for p in sorted(self.trace):self.b(p)
        for p,a in self.actual.items():
            assert sha(p.read_bytes())==a["actual"],p

def preflight():
    r=Reader()
    task=TASKS/(PREFIX+"_正式执行任务书_v1.0_待三方签批.md")
    sign=TASKS/(PREFIX+"_v1.0_三方签批记录.md")
    archive=TASKS/"Paraxis_O7P7-N16三轮支撑联合改善方向_v1.0_三方正式结项归档记录.md"
    past=TASKS/"Paraxis_O7P7-N16轮式侧足轮共触专项_v1.0_三方正式结项归档记录.md"
    stage=TASKS/"Paraxis_O7P7-N16阶段III双向足轮切换_v1.0_三方正式结项归档记录.md"
    r.pin(task,SEAL,sign,14100)
    raw=r.t(task)
    assert SEAL in r.t(sign)
    for p,fp,src in [(D,"F6FDA4244B3A1A44E4484FBCE159EE703B30992EB89DD803B5CF89858B55F112",archive),
        (W,"ECC16EE9B97E7C7166BC238A262A42D822A678EDFCDF417A4B60996D1619823D",past),
        (III,"BD63CB1CC4413B45D878AA07A0359CED2AE2D90637E48697759F534135D8D9E6",stage)]:
        assert fp in r.t(src)
        seal_manifest(r,p/"交付_SHA256.json",fp,src,p in (D,W))
    hist=III/"A0_输入指纹与前置调用账.json"
    for a in r.j(hist)["prior_inventory"]:
        r.pin(a["path"],a["actual"],hist,a.get("bytes"))
    for path,col in ((D/"输入终检与调用账.json","actual_inputs"),(W/"原件终检与实际读取.json","actual")):
        for a in r.j(path)[col]:
            key="sha256" if "sha256" in a else "actual"
            r.pin(a["path"],a[key],path,a.get("bytes"))
    # Verify transitive originals used by the preceding physical model before opening B.
    for a in r.j(W/"原件终检与实际读取.json")["actual"]:
        r.b(a["path"])
    r.pin(TASKS/(PREFIX+"研究提案_v1.0_待三方联合审核.md"),"7CFEC7682EA371FE797947A322129F9DB7AF578C4CF11F46BD852AC6573EF1F5",task,8654)
    for link in re.findall(r"\]\((<[^>]+>|[^)]+)\)",raw):r.b(TASKS/link.strip("<>"))
    budget=r.j(D/"输入终检与调用账.json")
    m=r.j(W/"联合审核机读.json")
    assert budget["cumulative"]==m["cumulative"]==12365 and m["used"]==len(r.lines(W/"调用.jsonl"))==len(r.lines(W/"返回.jsonl"))==8
    dec=r.j(D/"决策与独立解析复核.json")
    calc=r.j(D/"B_原量纲矩阵与速度回代.json")[5]
    start=r.j(W/"BCD_三轮降足有限接续与复核.json")["probes"][3]
    arow=r.j(D/"A_状态与指纹.json")
    pinned_state=arow["states"][5]
    cal=arow["frozen_geometry"]
    loads=r.j(D/"C_同帧格力与传力回读.json")[5]
    names=["B3_释放后探针4","D3_三轮最小已查足隙独立复配"]
    assert dec["row"]==calc["row"]==pinned_state["row"]==6 and start["s"]==17/1024
    assert [v["key"] for v in loads]==names and pinned_state["load_records"]==names
    phases=r.j(III/"A_四轮物理卡.json")
    assert {v["wheel"] for v in phases}=={"WM-L","WA-L","WM-R","WA-R"}
    for old in loads:
        packet=r.j(W/"同帧"/(old["key"]+".json"))
        v=r.b(W/old["raw_vector_archive"])
        assert sha(v)==old["raw_vector_sha256"]
        assert max(abs(np.load(io.BytesIO(v))["x"]))>0
        assert packet["pass_"] and mx(vec(packet["witness"]["body"])-start["body"])<1e-12
        assert mx(vec(packet["witness"]["metrics"]["torque"])-old["tau_Nm"])<1e-12
        assert mx(packet["witness"]["metrics"]["slot_contact_force"])==0.
    validate=calc["directions"][0]
    assert validate["mode"]=="固定 s" and validate["sdot"]==0.
    lam=dec["first_linear_bound"][0]/2
    assert lam==.02194964615472573 and abs(dec["shape_analytic"]["g_mm_per_lambda"]*lam+.170)<.001
    v=vec(validate["velocity"])
    body=vec(start["body"])
    t1=body.copy();t1[[0,1,5]]+=lam*v[:3]
    assert mx(v[:3]*1000-[210.29702090390919,0,-100])<1e-10 and v[15]==.04 and v[18]==0.
    assert mx(vec(dec["body_dot_world_mm_per_lambda"])*.001-v[:3])<1e-12
    assert mx(vec(calc["tangent"]["raw"])@v)<1e-12
    assert abs(calc["gap_left_mm"]-11.485242171064266)<1e-12 and abs(calc["abs_delta_X_mm"]-37.33146438905871)<1e-12
    assert pinned_state["phase"]==start["phase_from_start"] and start["phase_from_start"]["WA-L"] is None
    g=r.j(I/"A0_签批附录34项指纹.json")["appendix"]
    appendix={int(x["id"]):Path(x["path"]) for x in g}
    for i in (24,25,33,34):
        assert appendix[i] in r.pins
        r.b(appendix[i])
    r.finish()
    setup=dict(key=KEY,task_SHA256=SEAL,task_bytes=14100,A_calls=0,input_path=task,
        method="固定平面、原符号两圆根闭式；N16 保持归档符号的闭式反解",
        retry_rule="无迭代、无重试、不切换路线",
        capacities=dict(body_translation_m=.02,body_rotation_deg=3,foot_position_m=.02,leg_angle_deg=49,theta_offset_deg=10),
        tolerance=dict(leg_m=5e-5,ankle_m=1e-6,sole_normal=1e-8,sole_m=1e-7,wheel_m=1e-7,slip_m=1e-6,direction_scaled=1e-8),
        s=start["s"],lambda_target=lam,v0=v,columns=calc["tangent"]["cols"],
        row_scale=calc["tangent"]["row_scale"],column_scale=calc["tangent"]["col_scale"],
        body_start=body,body_target=t1,left_CPE_turn_rad=.04*lam,right_CPE_turn_rad=0,
        pose_reference=start["ref_pose"],sole_reference=start["ref_foot"],s_dot=0,
        full_direction=validate,start_wheel_phase=start["phase_from_start"],anchors=names,
        prior=12365,limits={"A":0,"B":8,"C":4},budget_transfers=0,strict_box_calls=0,
        errors=dict(modelling="冻结名义尺寸，排除制造、胎面、实体变形",
                    seed_input_guard_m=2e-12,seed_input_guard_rad=2e-12,
                    method="仅两个固定端值的 50 位有向标量输入／舍入传播；符号根、极点的刚体力臂传播，绝对值与最小值 1-Lipschitz",
                    raw_archive_compare="起点分离比对；保守差额以两端的独立界合并",
                    subtraction_guard_mm=1e-10))
    save("A_签批指纹与唯一目标.json",dict(**setup,dependencies=list(r.actual.values())))
    return r,setup,calc,start,cal,loads,appendix

if __name__=="__main__":
    rr,x,*_=preflight()
    print("A",len(rr.actual),x["s"],x["lambda_target"],x["body_target"])

