"""Frozen inputs, exact material geometry and per-package accounting."""
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
import csv
import json
import sys
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
CERT=BASE/"第六轮_O7P7左母起步首分段_闭环装配分支与传力区间证书"
sys.path.insert(0,str(CERT))
import branch_certificate as g
import inputs as previous

old=previous.old
f=previous.f
HIST=previous.HIST
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7共同E0与左母起步中点严格配载重建及纠偏目标一致性"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
SEAL="576b39919c5ddc46ca010bf22f6e384891ef0dd4ecd5356180e7e87158ecde1a"
APPROVAL="374189bc763e7a6421851193495d98d58f55ff87c2fc92406e5376039b79ff00"
START=11927
CALL_CAP={"E0":8,"mid":8,"independent":8}
BOX_CAP={"E0":24,"mid":24,"K":16}
iv=mp.iv
P=Fr


def js(file):
    return previous.f.read(Path(file))


def save(name,obj):
    (OUT/name).write_text(json.dumps(old.norm(obj),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def tab(name,rows):
    rows=old.norm(rows)
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as file:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(file,fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})


def journal(name):
    p=OUT/name
    return [json.loads(s) for s in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []


def log(name,row):
    with (OUT/name).open("a",encoding="utf-8") as file:
        file.write(json.dumps(old.norm(row),ensure_ascii=False)+"\n")


def pin():
    sha=previous.digest
    assert sha(TASK)==SEAL and sha(SIGN)==APPROVAL
    assert SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert "正式批准本版本，无需修改" in SIGN.read_text(encoding="utf-8-sig")
    assert js(CERT/"专项验收与总账.json")["cumulative_solver"]==START
    assert js(CERT/"关口一闭环证书及公共端点.json")["certified"]
    files={str(x):sha(x) for x in (TASK,SIGN,Path(__file__))}
    for folder in (CERT,HIST):
        manifest=folder/"专项交付_SHA256.json"
        files[str(manifest)]=sha(manifest)
        for name,d in js(manifest).items():
            path=folder/name
            assert sha(path)==d,name
            files[str(path)]=d
    for path,d in js(CERT/"冻结输入指纹.json")["SHA256"].items():
        assert sha(path)==d,path
        files[path]=d
    extra=(old.u.c.motor_table,old.hp.rm.masses,old.hp.augmented,old.u.c.mass_config,
           old.hp.rc.build,old.hp.direct)
    from inspect import getsourcefile
    for item in extra:
        if hasattr(item,"__wrapped__"):
            item=item.__wrapped__
        path=getsourcefile(item)
        files[path]=sha(path)
    for path in (old.hp.GEO,old.hp.MASS_FILE,old.jm.e.ARCHIVE,old.u.c.HERE/"CAD电机中心映射.json"):
        files[str(path)]=sha(path)
    save("输入版本与签批指纹.json",dict(inputs=files,task=SEAL,signature=APPROVAL,
         prior_calls=START,caps=CALL_CAP,interval_caps=BOX_CAP,python=sys.version,
         numpy=np.__version__,mpmath=mp.__version__,scipy=old.scipy.__version__))


def lp(pack,key,m,method):
    calls=journal("求解调用.jsonl")
    counts=Counter(x["pack"] for x in calls)
    assert counts[pack]<CALL_CAP[pack] and len(calls)<24 and START+len(calls)<24000
    row=dict(n=len(calls)+1,pack=pack,key=key,method=method)
    log("求解调用.jsonl",row)
    start=perf_counter()
    result=dict(row,status="exception")
    try:
        r=linprog(m["obj"],A_ub=m["ub"],b_ub=m["u"],A_eq=m["eq"],b_eq=m["b"],
             bounds=m["bounds"],method=method,options=dict(time_limit=24.,primal_feasibility_tolerance=1e-9,
                                                             dual_feasibility_tolerance=1e-9))
        result.update(status=int(r.status),message=r.message)
    finally:
        log("求解返回.jsonl",dict(result,elapsed_s=perf_counter()-start))
    return r


def box(pack,label,t,bits,action):
    calls=journal("区间评估.jsonl")
    assert sum(x["pack"]==pack for x in calls)<BOX_CAP[pack] and len(calls)<64
    row=dict(n=len(calls)+1,pack=pack,label=label,t=t,bits=bits,engine="mpmath.iv directed rounding")
    iv.prec=bits
    start=perf_counter()
    status="exception"
    try:
        result=action()
        status="evaluated"
    finally:
        log("区间评估.jsonl",dict(row,status=status,elapsed_s=perf_counter()-start))
    return result


def ivf(q):
    q=Fr(q)
    return iv.mpf(q.numerator)/q.denominator


def vector(values):
    return tuple(ivf(v) for v in values)


def middle(x):
    return float(iv.mpf(x).mid)


def area_grid():
    """Rational 5 mm grid and exact rectangular notch subtraction, SI output."""
    p=[];a=[]
    for ix in range(36):
        for iy in range(20):
            l,r=-150+5*ix,-145+5*ix
            b,t=-50+5*iy,-45+5*iy
            x,y=Fr(l+r,2),Fr(b+t,2)
            ll,rr=max(l,-150),min(r,-130)
            bb,tt=max(b,-16),min(t,16)
            cut=max(0,rr-ll)*max(0,tt-bb)
            effective=25-cut
            if cut and effective:
                x=(25*x-cut*Fr(ll+rr,2))/effective
                y=(25*y-cut*Fr(bb+tt,2))/effective
            p.append((x/1000,y/1000,Fr(-1,20)))
            a.append(effective)
    assert sum(a)==17360 and a.count(0)==24
    return p,a


def geometry_inputs(study):
    c=js(CERT/"冻结几何常数与已归档点值.json")
    c["base_inverse_signs"]=js(CERT/"姿态零位几何与由来.json")["base_inverse_signs"]
    s=f.system(study,0,"L",0.)
    sR=f.system(study,0,"R",0.)
    assert np.array_equal(s["ids"],sR["ids"]) and np.array_equal(s["ids"],np.arange(1440))
    assert np.array_equal(s["st"]["stance"],sR["st"]["stance"])
    assert np.array_equal(s["st"]["orientation"],sR["st"]["orientation"])
    assert np.array_equal(s["st"]["body"],sR["st"]["body"])
    mm=old.m.verify_mapping(s,sR)
    assert max(mm["rigid_max_reflect_error"],mm["axes_world_error"])<1e-8
    assert max(mm["geometry_max_mm"],mm["CoM_max_mm"])<1e-6
    c.update(spec=study.spec, layout=s["st"]["mass_definition"]["layout"],
       motor_table=old.u.c.motor_table(),mass_delta_x=float(old.hp.MASS_DELTA[0]),
       wheel_mass=float(study.bd[0].wheel_mass),added_aux=float(study.bd[0].aux_added_mass),
       sole_mass_kg=float(old.hp.NEW_MASS),body_cg=list(old.u.c.BODY_CG), foot_cg=list(old.hp.n.FOOT_CG),
       bp=float(old.BP),kp=float(old.KP),e0_numeric_mirror_check=mm)
    assert c["layout"]=="center"
    loc,area=area_grid()
    ref_pos,ref_area=old.hp.CELLDATA["HPT_slot32"]
    assert np.max(abs(np.asarray(loc,dtype=float)-ref_pos))<1e-12
    assert np.max(abs(np.asarray(area)-ref_area*1e6))<1e-8
    save("冻结参数与实际材料映射.json",c)
    return c
