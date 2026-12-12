"""Auditable read-only completion checks for the grid deliverable."""
from grid_core import *
from grid_screen import grid_edges
import ast
import re


def main():
    fingerprints=read("结项文件_SHA256.json")
    assert all(n.digest(HERE/f)==h for f,h in fingerprints.items())
    for path in HERE.glob("grid_*.py"):
        ast.parse(path.read_text(encoding="utf-8-sig"))
    result=read("验收与追溯.json")
    assert all(n.digest(Path(p))==v for p,v in result["verified_input_hashes"].items())
    records=lines("合并调用账.jsonl")
    assert len(records)==result["calls"] and result["cumulative"]==OLD+len(records)
    assert [v["specialty_call"] for v in records]==list(range(1,1+len(records)))
    independent=read("独立双侧验收与汇总.json")
    points=independent["results"]
    edges=grid_edges(points)
    assert len(edges)==36 and len({(q["start"],q["end"]) for q in edges})==12
    for q in independent["formal_cap_replays"]:
        v=q["result"]
        if not v["accepted"]:continue
        i=0 if q["support"]=="R" else 1
        assert max(abs(np.asarray(v["foot_load_N"])[i]))<=1.e-5
        assert abs(v["foot_load_N"][1-i][2]-147.15)<1e-5
        assert v["peak_Nm"]<=CAP+1e-7
        assert v["force_error_N"]<=1e-5 and v["moment_error_Nm"]<=1e-6
        assert v["geometry"]["ankle_closure_mm"]<=.05
    for q in lines("代表点诊断逐案.jsonl"):
        b=q.get("result",{})
        if not b.get("accepted"):continue
        limits=q["limits"]
        assert np.max(b["peak_pressure_kPa"])<=limits[0]+1e-6
        assert np.max(abs(np.asarray(b["geometry"]["motor_angles_deg"])))<=limits[1]+1e-7
        if limits[2] is not None:
            assert np.max(abs(np.asarray(b["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]))<=limits[2]+1e-7
        assert b["force_error_N"]<=1e-5 and b["moment_error_Nm"]<=1e-6
    u=read("组合1轮式归档复核.json")
    assert u["matched"]
    report=next(HERE.glob("Paraxis*.md")).read_text(encoding="utf8")
    refs=re.findall(r"\]\(<([^>]+)>\)",report)
    assert len(refs)>=17 and all(Path(s).is_file() for s in refs)
    print(len(fingerprints),"hashes",len(refs),"linked artifacts",len(records),"solver calls",result["endpoint_formal"])


if __name__=="__main__":main()

