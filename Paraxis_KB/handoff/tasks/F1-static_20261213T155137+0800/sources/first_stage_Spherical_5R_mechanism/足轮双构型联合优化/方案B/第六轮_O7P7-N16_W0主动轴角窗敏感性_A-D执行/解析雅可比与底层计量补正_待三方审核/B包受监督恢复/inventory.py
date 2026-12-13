"""Read archived bytes under the B outer supervisor; do not import the model."""
import hashlib
import json
import os
from pathlib import Path
import sys
from time import perf_counter_ns
from uuid import uuid4

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]
TAPE = HERE / "B包受监督恢复持久流水.jsonl"
records = {}
def sha(data):
    return hashlib.sha256(data).hexdigest().upper()
def event(name, **data):
    row = dict(event=name, pack="B", sub="common", run=os.environ["R"], at_ns=perf_counter_ns(),
               signed="053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF", **data)
    with TAPE.open("a", encoding="utf8", newline="\n") as f:
        f.write(json.dumps(row, ensure_ascii=False) + "\n")
        f.flush()
        os.fsync(f.fileno())
    assert json.loads(TAPE.read_bytes().splitlines()[-1]) == row
def read(path, expected=None):
    path = path.resolve()
    blob = path.read_bytes()
    got = sha(blob)
    if expected and expected != got:
        raise RuntimeError(f"fingerprint mismatch {path}")
    records[str(path)] = dict(observed_sha256=got, bytes=len(blob), expected_sha256=expected)
    return json.loads(blob) if path.suffix.lower()==".json" else blob

def append_file(path, payload):
    path=HERE / path
    temp=path.with_suffix(path.suffix+".writing")
    with temp.open("w",encoding="utf8",newline="\n") as f:
        json.dump(payload,f,ensure_ascii=False,indent=2,allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    temp.replace(path)
    assert json.loads(path.read_bytes())==payload
    return sha(path.read_bytes())

def main():
    deadline = int(os.environ["LIMIT_NS"])
    assert os.environ["P"]=="B" and perf_counter_ns() < deadline
    token = uuid4().hex
    event("reserve",kind="read_recovery",key="archival source inventory",id=token)
    status = "success"
    try:
        oldmanifest = read(OLD/"交付指纹.json","B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09")
        d = read(OLD/"A_冻结直接原件.json",oldmanifest["A_冻结直接原件.json"]["sha256"])["direct"]
        idx = read(OLD/"A_允许依赖预期索引.json",oldmanifest["A_允许依赖预期索引.json"]["sha256"])
        for k in ("S06","S13","S14","S09","T04","T15"):
            p = Path(d[k])
            v = read(p,idx[str(p).casefold()]["sha256"])
            print(k,str(p),list(v) if isinstance(v,dict) else len(v))
            if k in ("S06","S13","S14"):
                for a in ("info","geometry","result","foot"):
                    if a in v:
                        print(a,[x for x in v[a]] if isinstance(v[a],dict) else type(v[a]).__name__)
        for p in idx.values():
            pp = Path(p["path"])
            if pp.name in ("paraxis_stage_b_ankle.py","paraxis_round5_loads.py","paraxis_staged_paths.py","paraxis_wheel_compliance.py",
                            "P0_姿态与敏感性.json","P0_单足最小电机与提前支持.json","397mm路径来源.json") or "扭簧" in pp.name:
                read(pp,p["sha256"])
                print("dependency",p["sha256"],pp)
        for k in ("F0","F1"):
            name=f"B_{k}_主几何.json"
            v=read(OLD/name,oldmanifest[name]["sha256"])
            print(k,list(v["original_info"]),list(v))
    except BaseException as e:
        status=f"{type(e).__name__}: {e}"
        raise
    finally:
        (HERE/"受监督依赖初核.json").write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding="utf8")
        event("return",id=token,kind="read_recovery",status=status)

if __name__=="__main__":
    main()
