"""Freeze signed provenance and exact endpoint / operator definitions."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys
from collections import Counter
from time import perf_counter

import numpy as np
import mpmath as mp

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
PRIOR=BASE/"第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"
sys.path.insert(0,str(PRIOR))
import setup_strict as s
import strict_model as frozen
import endpoint as endpoints
import interval_jet as J

iv=mp.iv
read=s.js
sha=s.previous.digest
ivf=s.ivf
g=s.g
A,S,M,D,X=frozen.A,frozen.S,frozen.M,frozen.D,frozen.X
CAP={"A":64,"B":80,"C":80,"D":32}
START=11931
SEAL="9dfa3df026fa749ca8fbdff8386e12fc62ee53afee2c9c0989bf4bcad8a7a1c6"
SIGN_SEAL="be07714a554112a86b1e723d6c0c4c6bc32eea6a8e7de37c54f3db4df7c2e3c0"
STEM="Paraxis_O7P7左母起步首分段全约束区间验证"
TASK=s.TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=s.TASKS/(STEM+"_v1.0_三方签批记录.md")
LIFT=J.lifted(frozen)


def save(name,obj):
    (OUT/name).write_text(json.dumps(s.old.norm(obj),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def journal():
    p=OUT/"逐次区间评估.jsonl"
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []


def logging(pack,label,t,level,bits,fn,parent=None):
    used=journal()
    assert len(used)<256 and sum(x["pack"]==pack for x in used)<CAP[pack] and level<=16
    r=dict(id=len(used)+1,pack=pack,label=label,t=list(t),depth=level,precision_bits=bits,parent=parent,
           state_box="两腿 Roll ±0.02 rad，Yaw 扭转 ±0.75 rad；经前序整段唯一解析根消元")
    begin=perf_counter()
    iv.prec=bits
    try:
        r.update(fn())
    except (ValueError,ZeroDivisionError,AssertionError) as e:
        r.update(passed=False,error=repr(e))
    r["elapsed_s"]=perf_counter()-begin
    with (OUT/"逐次区间评估.jsonl").open("a",encoding="utf-8") as f:
        f.write(json.dumps(s.old.norm(r),ensure_ascii=False)+"\n")
    print(r["id"],pack,label,r["t"],"pass",r.get("passed"),r.get("error",""),flush=True)
    return r


def pins():
    assert TASK.stat().st_size==7890 and sha(TASK)==SEAL and sha(SIGN)==SIGN_SEAL
    assert SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    m=PRIOR/"专项交付_SHA256.json"
    things={str(x):sha(x) for x in (TASK,SIGN,m)}
    for name,v in read(m).items():
        p=PRIOR/name
        assert sha(p)==v,name
        things[str(p)]=v
    for p,v in read(PRIOR/"输入版本与签批指纹.json")["inputs"].items():
        assert sha(p)==v,p
        things[p]=v
    assert read(PRIOR/"专项验收与双账.json")["cumulative"]==START
    assert read(PRIOR/"K两端单侧极限证书.json")["function_right_limit_equals_mid_exact"]
    assert read(s.CERT/"关口一闭环证书及公共端点.json")["certified"]
    save("冻结输入与签批指纹.json",dict(inputs=things,task_bytes=TASK.stat().st_size,task=SEAL,signature=SIGN_SEAL,
        boxes=CAP,solve_before=START,solve_cap=0,python=sys.version,numpy=np.__version__,mpmath=mp.__version__))
    return things


def enclosure(x):
    return [g.lower(iv.mpf(x)),g.upper(iv.mpf(x))]


def mxabs(x):
    return g.upper(abs(iv.mpf(x)))


def state(l,r):
    return iv.mpf([l,r])


def jmodel(c,l,r):
    return LIFT.model(c,J.Jet(state(l,r),1,0))


def endpoint_data(c,curve,world,t,key):
    p=read(PRIOR/curve[key])
    assert p["t"]==t
    return p


def prepare():
    c=read(PRIOR/"冻结参数与实际材料映射.json")
    curve=read(PRIOR/"左母首段新曲线_v1.json")
    pts,area=endpoints.rational_grid(c)
    Mq=endpoints.world_operator(c,pts)
    assert sha(curve["K_original_file"])==curve["K_hash"]
    with np.load(curve["K_original_file"],allow_pickle=False) as za:
        K=za["000_L_router"][0]
        oldmat=za["000_L_world_matrix"]
        ids=za["000_L_material_id"]
        assert np.array_equal(ids,np.arange(1440))
    KK=[[Q(float(k)) for k in row] for row in K]
    nonzero=[k for k,row in enumerate(KK) if any(row)]
    right=tuple(np.arange(720,1440)*3+2)
    left=tuple(np.arange(720)*3+2)
    subsets=[tuple(int(j) for j in a) for a in (left,right)]
    # Constant physical rows reconstructed from binary foot pivots and exact cut mesh.
    PivL,PivR=[tuple(map(Q,z)) for z in c["frozen_feet_world_m"]]
    zp=PivL[2]+Q(c["offset_m"])
    assert PivL[2]==PivR[2]
    Dp=PivL[1]-PivR[1]
    err=[[sum(Mq[i][col]*KK[col][j] for col in nonzero if Mq[i][col])-int(i==j)
         for j in range(8)] for i in range(8)]
    diff=[sum(abs(aa-Q(float(bb))) for aa,bb in zip(a,b)) for a,b in zip(Mq,oldmat)]
    normal_K=[[sum(KK[i][j] for i in r) for j in range(8)] for r in subsets]
    rep=[endpoint_data(c,curve,Mq,0.,"E0"),endpoint_data(c,curve,Mq,.5,"mid")]
    zero=bool(np.all(K[np.repeat(area==0,3)]==0.))
    assert zero and int(sum(area==0))==48
    return dict(c=c,curve=curve,pts=pts,area=area,operator=Mq,KK=KK,K=K,err=err,
                encoded_error_row_sum=diff,normal_K=normal_K,rep=rep,ids=ids,zero_K=zero,
                zp=zp,Dp=Dp,PivL=PivL,PivR=PivR)


def ends(d):
    ends=[frozen.model(d["c"],ivf(Q(t))) for t in (0,Q(1,2))]
    readback=[]
    for r,z in zip(d["rep"],ends):
        f,_=endpoints.evaluate_repr(r,z,d["operator"])
        assert all(all(x==iv.mpf(0) for x in q) for i,q in enumerate(f) if d["area"][i]==0)
        readback.append(f)
    return ends,readback


def enclosure_round_trip(r):
    a,b=r
    return iv.mpf([a,b])
