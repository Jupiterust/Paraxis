"""Use the original watchdog for post-stop arithmetic only."""
from time import perf_counter_ns as tick
BEGIN = tick()
from importlib.util import module_from_spec, spec_from_file_location
import sys
from gate import HERE, OLD, LOG, SUP_MANIFEST, SOURCE_TAPE, REVIEWED, obj, register_file, history

def main():
    register_file(REVIEWED / "C-Z化简补正持久流水.jsonl", SOURCE_TAPE)
    register_file(OLD / "交付指纹.json", SUP_MANIFEST)
    source = OLD / "supervisor.py"
    register_file(source, obj(OLD / "交付指纹.json")["supervisor.py"]["sha256"])
    assert LOG.read_bytes().startswith((REVIEWED / "C-Z化简补正持久流水.jsonl").read_bytes())
    spec = spec_from_file_location("frozen_close_supervisor", source)
    sup = module_from_spec(spec)
    spec.loader.exec_module(sup)
    lock = HERE / "supervisor.running"
    lock.touch(exist_ok=False)
    try:
        sup.BASE, sup.LOG, sup.BEGIN = HERE, LOG, BEGIN
        assert sum(r["event"] == "reserve" and r.get("kind") == "LP" for r in history()) == 1
        sys.argv = [sys.argv[0], "C", "51", "diagnose.py"]
        return sup.main()
    finally:
        lock.unlink()

if __name__ == "__main__":
    raise SystemExit(main())