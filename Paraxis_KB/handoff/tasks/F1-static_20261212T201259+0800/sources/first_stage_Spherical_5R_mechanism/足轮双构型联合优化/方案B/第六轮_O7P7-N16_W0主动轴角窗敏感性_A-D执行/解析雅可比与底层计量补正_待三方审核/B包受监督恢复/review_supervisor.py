"""Account for the B report and reopened tail with the same frozen supervisor."""
from time import perf_counter_ns
BEGIN=perf_counter_ns()
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]
mf=OLD/"交付指纹.json"
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert sha(mf)=="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
source=OLD/"supervisor.py"
assert sha(source)==json.loads(mf.read_bytes())["supervisor.py"]["sha256"]
spec=spec_from_file_location("frozen_supervisor",source)
s=module_from_spec(spec)
spec.loader.exec_module(s)
s.BASE=HERE
s.LOG=HERE/"B包受监督恢复持久流水.jsonl"
s.BEGIN=BEGIN
sys.argv=[sys.argv[0],"B","common","deliver.py"]
raise SystemExit(s.main())
