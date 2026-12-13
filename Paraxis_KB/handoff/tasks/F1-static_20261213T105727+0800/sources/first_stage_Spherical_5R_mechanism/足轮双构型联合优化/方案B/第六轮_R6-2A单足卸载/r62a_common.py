"""Shared immutable inputs, pressure LPs and counted dispatches for R6-2A."""
from collections import Counter
from contextlib import contextmanager
import csv
from hashlib import sha256
import json
from datetime import datetime
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy import sparse

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
OLD=BASE/"第六轮_R6-2有界分级筛选"
TASK=BASE/"第六轮_任务书待联合审核"/"Paraxis_R6-2A_单足卸载有限补充任务书_v1.0_待联合审核.md"
sys.path.insert(0,str(OLD))
import r62_detailed as d
import r62_model as m

SPECS=(("C021_250_250","C021",.25,False),("C022_300_300","C022",.30,False),
       ("N0372_400_400","N0372",.40,False),("H4008_400_400","H4008-control",.40,False),
       ("C021_250_400","C021",.40,True))
TOPO=("common_C2","offset14_C2")
MODE=("E","E")
TIME=np.linspace(0.,2.,17)
COND=dict(mu=.45,pressure_kPa=100.,torque_Nm=11.16,short_Nm=30.47,
          theta_half_deg=10.,active_deg=50.,cop_inset_mm=5.,axis_tol_Nm=.020,
          contact_m=5e-5,force_N=1e-5,moment_Nm=1e-6,force_ramp_N_s=220.)
RHS_COP=.005
LIMITS={"main":1500,"diagnostic":300,"review":200}
G=m.G
TOTAL=15.*G


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def csv_rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def json_default(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    if isinstance(x,Path):
        return x.as_posix()
    raise TypeError(type(x).__name__)


def dump(filename,x):
    with (HERE/filename).open("x",encoding="utf-8") as f:
        json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False,default=json_default)
        f.write("\n")


def table(filename,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (HERE/filename).open("x",encoding="utf-8-sig",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=keys)
        wr.writeheader()
        for row in rows:
            wr.writerow({k:json.dumps(v,ensure_ascii=False,default=json_default,allow_nan=False)
                         if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in row.items()})


def log(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig") as f:
        return [json.loads(line) for line in f if line.strip()]


def hash_file(p):
    return sha256(p.read_bytes()).hexdigest()


def recorded(stage=None):
    paths=sorted(HERE.glob("R62A_调用_*.jsonl"))
    return [dict(source=p.name,**r) for p in paths for r in log(p) if stage is None or r["stage"]==stage]


class Ledger(m.Budget):
    """Count failed and nested calls in the original envelopes, including resumed dispatches."""
    def __init__(self,bucket,run):
        old=log(OLD/"R6-2_全阶段合并调用.jsonl")
        previous=recorded()
        partition=Counter(x["stage"] for x in previous)
        assert len(old)==3397
        assert dict(Counter(x["section"] for x in old))==dict(light=1998,detailed=1347,review=52)
        maximum=min(LIMITS[bucket]-partition[bucket],2000-len(previous))
        super().__init__(bucket,maximum,len(old)+len(previous))
        self.path=HERE/f"R62A_调用_{bucket}_{run}.jsonl"
        if self.path.exists():
            raise RuntimeError(f"Run already registered {self.path.name}")
        self.previous=previous

    def remaining_case(self,label,case_cap):
        count=sum(x["stage"]==self.stage and x["config"].split("/")[0]==label for x in self.previous)
        count+=sum(n for k,n in self.per_candidate.items() if k.split("/")[0]==label)
        return max(0,case_cap-count)


@contextmanager
def free_roll_model():
    options=list(m.ankle.OPTIONS)
    # Archived search selected OPTIONS[4] for the offset chain; its 9 N m/rad
    # roll spring is outside this supplemental task. Keep positions and order.
    options[4]=m.replace(options[4],k_roll=0.)
    with patch.object(m.ankle,"OPTIONS",tuple(options)):
        yield


def sources():
    cases=load(OLD/"R6-2_详细候选输入.json")
    available={r["id"]:r for r in (*cases["controls"],*cases["historical"],*cases["new"])}
    return {name:dict(id=name,record=available[key],feet=feet,diagnostic=diagnostic)
            for name,key,feet,diagnostic in SPECS}


def from_case(case):
    rec=case["record"]
    sc=m.scenario(rec,case["feet"],active=50.,theta=10.)
    design=m.make_design(rec)
    if design is None:
        raise RuntimeError(f"Archived branch mismatch {case['id']}")
    return design,sc,m.lat.anchors(sc)


def pose_state(design,sc,feet,x,topo,laws,neutral):
    with np.errstate(invalid="ignore",divide="ignore"):
        return d.state(design,sc,np.asarray(x),feet,d.STANCE,topo,laws,neutral)


def strict_geometry(st):
    failure=d.clean_geometry(st,MODE)
    if failure:
        return failure
    if not np.isfinite(st["st"]["cg"]).all() or not np.isfinite(st["motor_deg"]).all():
        return "non_finite_geometry"
    if max(abs(st["pressure_lowest_m"]))>COND["contact_m"]:
        return "anchored_sole_contact_gap"
    return None


def pose_data(st):
    if st is None:
        return {}
    return dict(d.sample_metrics(st),ankle_axes_world=st["axes"],ankle_axis_origins_m=st["base"],
                required_contact_axis_Nm=st["goal"],reference_motor_contributions_Nm=st["extra"])


def base_system(st,design,cap=11.16,targets=(),full=True):
    return m.contact_system(st["st"],design,MODE,st["stance"],st["orientation"],shape="original",
                            full=full,cap=cap,targets=targets,
                            axis_data=(st["axes"],st["base"],st["goal"]),motor_extra=st["extra"])


def lp(system,budget):
    return d.solve_pressure(system,budget)


def stable_solution(system,res):
    if not res.success:
        return None
    met=m.result_metrics(system,res.x)
    axis=np.asarray(met["signed_passive_error_Nm"])
    if (met["force_error_N"]>COND["force_N"] or met["moment_error_Nm"]>COND["moment_Nm"] or
        max(abs(axis).ravel())>COND["axis_tol_Nm"]+1.e-7):
        return None
    return met


def left_objective(system):
    original=system["force"][0,0,2].copy()
    return dict(system,obj=original)


def joint_lp(systems,times,budget,rate=220.):
    joint=m.independent(systems)
    weights=[len(s["bounds"]) for s in systems]
    offset=np.r_[0,np.cumsum(weights)]
    ir=[]; ic=[]; v=[]; rhs=[]
    for i,(a,b) in enumerate(zip(systems,systems[1:])):
        af=a["force"].reshape(18,-1)
        bf=b["force"].reshape(18,-1)
        for r1,r2 in zip(af,bf):
            j=np.flatnonzero(r1); k=np.flatnonzero(r2)
            if len(j)+len(k)==0:
                continue
            for sign in (-1.,1.):
                ir.extend([len(rhs)]*(len(j)+len(k)))
                ic.extend(list(offset[i]+j)+list(offset[i+1]+k))
                v.extend(list(sign*r1[j])+list(-sign*r2[k]))
                rhs.append(rate*(times[i+1]-times[i]))
    coupled=sparse.csr_matrix((v,(ir,ic)),shape=(len(rhs),int(offset[-1])))
    joint["ub"]=sparse.vstack((joint["ub"],coupled),format="csr")
    joint["u"]=np.r_[joint["u"],rhs]
    joint["obj"]=np.zeros(offset[-1])
    # Physical minimum terminal load on the left. An immaterial torque tie
    # breaker is avoided so that the endpoint load is the true LP objective.
    joint["obj"][offset[-2]:]=systems[-1]["force"][0,0,2]
    result=lp(joint,budget)
    if not result.success:
        return result,None
    metrics=[]
    for i,system in enumerate(systems):
        check=m.result_metrics(system,result.x[offset[i]:offset[i+1]])
        axis=np.asarray(check["signed_passive_error_Nm"])
        if (check["force_error_N"]>COND["force_N"] or check["moment_error_Nm"]>COND["moment_Nm"] or
            max(abs(axis).ravel())>COND["axis_tol_Nm"]+1.e-7):
            return result,None
        metrics.append(check)
    return result,metrics


def metadata():
    inputs=[TASK,OLD/"R6-2_详细候选输入.json",OLD/"R6-2_卸载局部补偿逐帧.csv",
            OLD/"R6-2_详细实时逐帧.jsonl",OLD/"R6-2_全阶段合并调用.jsonl",
            OLD/"R6-2_独立复核.json",OLD/"r62_detailed.py",OLD/"r62_model.py",
            BASE/"第六轮_R6-1基线回归"/"R6-1_统一验收配置.json"]
    return dict(recorded_at=datetime.now().astimezone().isoformat(timespec="seconds"),
                approval="Project owner approved v1.0 in the execution chat. Two analysis approvals recorded in the review chat on 2026-12-01.",
                input_fingerprints={p.as_posix():hash_file(p) for p in inputs},
                script_fingerprints={p.name:hash_file(p) for p in sorted(HERE.glob("r62a_*.py"))},
                windows=COND,node_times_s=TIME,old_budget_used=3397,maximum=LIMITS,
                first_round_cap_per_configuration=150,extra_caps=[250,250,100,100,50],
                angles="theta and phi in legacy explicit order, hardware limits unknown, numerical only",
                unmodified_geometry=True,offset_roll_stiffness_Nm_rad=0.,random_seed=None)