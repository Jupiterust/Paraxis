"""Read the exact authorized task, contact evidence and source dependencies."""
import csv,hashlib,io,json,re,sys,os
from pathlib import Path
import numpy as np
OUT=Path(__file__).resolve().parent
BASE=OUT.parent
ROOT=BASE.parent.parent
TASKS=BASE/"第六轮_任务书待联合审核"
SPACE=BASE/"第六轮_O7P7-N16三轮支撑X终点空间切向能力"
PLAN=BASE/"第六轮_O7P7-N16三轮支撑X终点多窗口灵敏度"
MOVE=BASE/"第六轮_O7P7-N16三轮支撑局部延拓与方向效率"
PRE=BASE/"第六轮_O7P7-N16第6行原窗内单步联合改善"
III=BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
I=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
PFX="Paraxis_O7P7-N16三轮支撑X终点等收差净恢复方向首次空间有限步验证"
SHA="8E343804224A39D62831DEA54B6CA3E13CDDF2F3ED80FDA1DDB6C947D71DAD2D"
PROPOSAL="EFD88E78FFA7203F6139683797A55A09AEFE0694A07C84DD05A94E4558FB5E6D"
KEY="X_End_等收差净恢复_K012_lambda0.1"
RNAMES=["WM-L","WA-L","WM-R","WA-R"]
KEEP=(0,2,3)
NAMES=[f"{s}_M{i}" for s in "LR" for i in (1,2,3,4)]+[f"{s}_N16_{j}" for s in "LR" for j in (1,2)]
UP=np.eye(3)[2]
def ar(x):return np.array(x,dtype=float)
def mx(x):return float(np.max(abs(np.asarray(x)),initial=0))
def h(x):return hashlib.sha256(x).hexdigest().upper()
def enc(x):
    if isinstance(x,(np.ndarray,np.generic)):return x.tolist()
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x))
def out(n,x):
    (OUT/n).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=enc,allow_nan=False)+"\n",encoding="utf8")
def read(n):return json.loads((OUT/n).read_text(encoding="utf-8-sig"))
def tab(n,rows):
    with (OUT/n).open("w",newline="",encoding="utf-8-sig") as f:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,keys);w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=enc) if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in r.items()})
def lines(n):
    p=OUT/n
    return [json.loads(s) for s in p.read_text(encoding="utf8").splitlines()] if p.exists() else []
def append(n,x):
    with (OUT/n).open("a",encoding="utf8") as f:
        f.write(json.dumps(x,ensure_ascii=False,default=enc)+"\n")
        f.flush();os.fsync(f.fileno())

class Ledger:
    def __init__(self):self.pinset={};self.data={};self.runtime=set();self.guard=set()
    def pin(self,p,fp,src,len_=None):
        p=Path(p).resolve()
        if p in self.pinset:assert self.pinset[p][0]==fp,p
        self.pinset[p]=(fp,str(src),len_)
    def b(self,p,use):
        p=Path(p).resolve()
        self.guard.add(p)
        try:b=p.read_bytes()
        finally:self.guard.remove(p)
        q=h(b);exp,src,size=self.pinset.get(p,(None,"现场登记",None))
        assert (exp is None or q==exp) and (size is None or size==len(b)),p
        old=self.data.get(p,{})
        assert old.get("sha256",q)==q
        self.data[p]=dict(path=str(p),sha256=q,expected=exp,bytes=len(b),source=src,
                         uses=sorted(set(old.get("uses",[])+[use])))
        return b
    def t(self,p,use):return self.b(p,use).decode("utf-8-sig")
    def j(self,p,use="归档配置"):return json.loads(self.t(p,use))
    def csv(self,p):return list(csv.DictReader(self.t(p,"归档几何参数").splitlines()))
    def check(self):
        for p,q in list(self.data.items()):assert h(p.read_bytes())==q["sha256"],p
    def hook(self):
        def event(name,args):
            if name!="open" or not isinstance(args[0],(str,bytes)):return
            p=Path(os.fsdecode(args[0]))
            if not p.is_absolute() or not p.is_relative_to(ROOT) or p.is_relative_to(OUT):return
            if isinstance(args[1],str) and any(c in args[1] for c in "wax+"):
                raise RuntimeError(f"Frozen input write rejected {p}")
            if p.is_file() and p not in self.guard:
                assert p in self.pinset or p in self.data,p
                self.runtime.add(p)
                if p not in self.data:self.b(p,"已核验运行依赖")
        sys.addaudithook(event)

def inputs():
    r=Ledger()
    t=TASKS/(PFX+"_正式执行任务书_v1.0_待三方签批.md")
    p=TASKS/(PFX+"_正式研究提案_v1.0_待三方联合审核.md")
    s=TASKS/(PFX+"_v1.0_两位分析Agent签批记录.md")
    r.pin(t,SHA,s,12576);r.pin(p,PROPOSAL,t,7522)
    r.pin(s,"D132ECFB822EA52774E353F51FE9BC7494D52A7DBB71DC04B9A02B95785AD9F3","本次签批原件实读",1051)
    signed=r.t(s,"两位分析 Agent 的正式签批")
    task=r.t(t,"执行准入及额度")
    assert SHA in signed and "分析 Agent 1 | 已核对原稿" in signed and "分析 Agent 2 | 已于" in signed
    auth=dict(approval_message=dict(role="user",verbatim="我也同意",
        context_verbatim="是否同意数学 Agent 按指纹 "+SHA+" 执行本版任务书？",
        message_relationship="本聊天用户最新消息同一条内，锁定指纹、λ、K012和额度后直接确认"),
        signature_input=str(s),task_sha=SHA,proposal_sha=PROPOSAL,signed_version_unchanged=True)
    out("A_负责人原始确认关联.json",auth)
    for folder,size in ((SPACE,18),(MOVE,47),(PLAN,16),(PRE,22)):
        m=folder/"交付_SHA256.json"
        items=r.j(m,"归档原交付清单")
        assert len(items)==size,(m,len(items))
        for rel,rec in items.items():
            q=folder/rel
            r.pin(q,rec["sha256"],m,rec["bytes"])
        for rel in items:r.b(folder/rel,"历史清单逐项复核")
    book=r.j(SPACE/"执行账与指纹终检.json","上一专项起止账与传递依赖")
    assert book["cumulative"]==book["prior"]==12375 and book["new_poses"]==0
    for q in book["source_files"]:r.pin(q["path"],q["sha256"],SPACE/"执行账与指纹终检.json",q["bytes"])
    for q in book["source_files"]:r.b(q["path"],"上次实际读取的传递依赖")
    def ref(p0,txt):
        res=[(p0.parent/q.strip("<>")).resolve() for q in re.findall(r"\]\((<[^>]+>|[^)]+)\)",txt)]
        for i in res:r.b(i,"签批任务书或提案正文引用")
        return res
    plen=ref(p,r.t(p,"研究提案版本")); main=ref(t,task)
    assert len(plen)==4
    X=r.j(MOVE/"X_End_B几何.json","起点坐标及原支")
    A=r.j(SPACE/"A_空间矩阵秩与平面回归.json","空间24列矩阵、K012与原窗口")
    B=r.j(SPACE/"B_空间方向与效率证据.json","唯一主见证")
    oldInput=r.j(MOVE/"A_签批回归与路线冻结.json","固定C1机身与参考足印")
    k0=BASE/"第六轮_O7P7-N16三轮支撑左足与足位联合改善方向"
    k=r.j(k0/"A_状态与指纹.json","原闭式尺寸及踝零位")["frozen_geometry"]
    k["aux"]=ar(k["aux"]);k["chart_neutral_pitch_rad"]=ar(k["chart_neutral_pitch_rad"])
    ap={int(q["id"]):Path(q["path"]) for q in r.j(I/"A0_签批附录34项指纹.json")["appendix"]}
    for j in (24,25,33,34):r.b(ap[j],"原N16及足板资料")
    wheelcards=r.j(III/"A_四轮物理卡.json","轮轴方向、自由轴与胎带")
    for q,use in ((III/"phase3.py","原轮胎几何生成器"),
       (III/"phase3_execute.py","同帧原虚功和受力复核"),
       (ROOT/"paraxis_contact_model.py","上部几何与闭锁公式"),
       (ROOT/"paraxis_stage_b_ankle.py","14mm踝拓扑与轴序"),
       (PRE/"step_c.py","原固定端点装配、质量及空间代理")):
        r.b(q,use)
    view=B["comparisons"]["等收差且净恢复"]
    expected=ar([-.824140990730404,1.,.005162574857306933,0.,0.,.02547132790648463,0.])
    assert np.array_equal(ar(view["y"]),expected) and X["key"]=="X_End" and oldInput["s"]==17/1024
    domain=next(q for q in A["named_branches"] if q["id"]=="K012")
    v0=ar(view["physical_24"])
    assert mx(ar(A["basis"])@expected-v0)<1e-12
    assert mx((ar(domain["equivalent_J"])@v0)/domain["row_scale"])<1e-8
    force=[]
    with np.load(io.BytesIO(r.b(MOVE/"X_End_同点矩阵.npz","X_End同点原静力矩阵"))) as m:
        for pack,part in (("C","主配载"),("D","独立复核")):
            rec=r.j(MOVE/f"X_End_{pack}{part}.json","原同点实证")
            raw=r.b(MOVE/rec["solver"]["vector"],"原始力向量不重求")
            x=np.load(io.BytesIO(raw))["x"]
            assert rec["pass_"] and mx(ar(rec["whole_witness"]["body"])-X["body"])<1e-12 and mx(m["A"]@x-m["b"])<1e-5
            assert max(m["U"]@x-m["u"])<1e-7 and mx(-(m["axis_map"]@x[:-1]+m["gravity"])-rec["signed_torque_Nm"])<1e-6
            assert min(rec["retained_normal_lower_N"])>0 and rec["full_sole_grid"]["zero"] and rec["each_WA_L_band_zero"]
            force.append(dict(key=rec["solver"]["key"],physical_wheels=rec["whole_witness"]["all_wheels"],hash=h(raw),
                 wheel_lower_N=rec["retained_normal_lower_N"],solver=rec["solver"]["backend"]))
    for rec in force:
        for j,w in enumerate(rec["physical_wheels"]):
            assert RNAMES[j]==w["wheel"] and mx(ar(w["axis"])-X["wheels"][j]["axis"])<1e-12
            assert len(w["contact_xyz_m"])==[1,4,1,4][j]
            if j==3:
                assert not np.any(ar(w["forces_N"])[:3]) and w["forces_N"][3][2]>0
    limits=next(TASKS.glob("*轮式侧足轮共触构型搜索*正式执行任务书*"))
    rt=r.t(limits,"原物理残差、接触与水平窗口口径")
    for word in ("10⁻⁵ N","10⁻⁶ N·m","10⁻⁸ W","5×10⁻⁵ m","10⁻⁷ m","实际足体保持水平"):assert word in rt
    r.check()
    plan=dict(key=KEY,plan_sha=SHA,auth=auth,s=17/1024,lambda_target=.1,only_contact="K012",fixed_full_input=expected,
        limits=dict(A=0,B=8,C=2,D=2,leg_m=5e-5,ankle_m=1e-6,normal_m=1e-7,sole_normal=1e-8,
          force_N=1e-5,moment_Nm=1e-6,power_W=1e-8,torque_map_Nm=1e-6,numeric_lp_tolerance=1e-9),
        references=main,proposal_references=plen,prior=12375,opt_befores=0,predecessor_key="X_End",
        start_wheel_force=force,initial_phase=X["phase"],
        start_tangent=v0,raw_angular_matrix=A["basis"],start_geometry=dict(body=X["body"],joints=X["position_reconstructed"],sole=X["foot"]),
        method="原有向平面交圆恢复每腿；WA-R共轴约束恢复机身Y。左主轮侧向无滑的唯一标量初值问题用τ=0解析幂级数和全段解析界；只读取系数及唯一端点。",
        free_and_gauge=["WA-L相对自由转子沿授权取常量；保留宿主运动","三接地轮相位由原相位和同轮滚动路程积分得到"],
        original_limits_source=limits,dependencies=list(r.data.values()))
    out("A_唯一目标与接触键.json",plan)
    return r,plan,X,A,B,k,ap,oldInput

if __name__=="__main__":print("A",len(inputs()[0].data))

