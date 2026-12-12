"""Load the actual approved source graph with optimizer entry points blocked."""
import sys
import numpy
import scipy.optimize

def stop(*a,**k):
    raise RuntimeError("A0 forbids new solves")
for name in ("minimize","linprog","least_squares","root","fsolve","milp","root_scalar"):
    setattr(scipy.optimize,name,stop)

from phase2 import *
from phase2_a import execute_A

import_reads=set(TRACE)
catalog,files,info=precheck()
ctx=n16.configuration(files)
TRACE.clear()
# Reread the Stage I manifest, actual case payloads, and general model runtime dependencies.
info_inputs=[Path(info["task"]),Path(info["signature"]),STAGE/"交付_SHA256.json",STAGE/"原件执行后SHA256回验.json",
              STAGE/"A0_签批附录34项指纹.json", STAGE/"执行版本.json",STAGE/"关口_联合审核机读.json",
              STAGE/"调用_新增求解.jsonl",STAGE/"调用返回.jsonl"]
for p in info_inputs:
    p.read_bytes()
ctx=n16.configuration(files)
for side in "LR":
    for f in (0,63,63.5,64,65,66,68,72,76,79,80):
        st,reason,source=problem(ctx,side,f)
        assert st is not None,(side,f,reason)
for side in "LR":
    for tag in ("杆增驱减","杆减驱增","8Nm","12Nm"):
        j(STAGE/"逐帧"/f"D_{side}_064_{tag}.json")
rec=execute_A(ctx)
dep=audit_reads(catalog)
registered={str(p):sha(p) for p in sorted(OUT.glob("phase2*.py"))}
RUNS.mkdir(exist_ok=True)
data=dict(status="三方签批同一版本；实际读取文件与预期指纹一致",
          authorized=True,**info,task_sha256=SEAL,sign_digest=sha(Path(info["signature"])),
          stage_I_manifest_digest=sha(STAGE/"交付_SHA256.json"),actual_project_inputs=dep,
          stageII_source_fingerprints=registered,python=sys.version,scipy=scipy.__version__,
          numpy=np.__version__,executable=sys.executable,platform=platform.platform(),
          units="m/N/N·m/rad；世界z地面；格压力kPa；49°只限八腿轴",
          stageII_new_solver_calls=0,strict_boxes=0,baseline_pass=[(x["side"],x["frame"],x["passed"]) for x in rec])
save("A0_执行前实际依赖与前置账.json",data)
print("prior",info["prior"],"project dependencies",len(dep),"A",data["baseline_pass"])
