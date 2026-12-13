"""Continue the frozen supervisor clocks on a byte-preserving ledger branch."""
from time import perf_counter_ns as tick
BEGIN = tick()
from importlib.util import module_from_spec, spec_from_file_location
import os
import sys
from gate import (ARCH, OLD, HERE, REVIEWED, LOG, AUTH, AUTH_FILE, KEY, SLOT, SOURCE_TAPE,
                  SOURCE_MANIFEST, SUP_MANIFEST, register_file, obj, history, versions)


def main():
    mode, = sys.argv[1:]
    if mode not in ("empty", "timeout", "preflight", "execute", "report"):
        raise PermissionError("only replacement modes are supported")
    register_file(AUTH_FILE, AUTH)
    source_tape = REVIEWED / "C-Z化简补正持久流水.jsonl"
    register_file(source_tape, SOURCE_TAPE)
    register_file(REVIEWED / "交付指纹.json", SOURCE_MANIFEST)
    manifest = OLD / "交付指纹.json"
    register_file(manifest, SUP_MANIFEST)
    source = OLD / "supervisor.py"
    register_file(source, obj(manifest)["supervisor.py"]["sha256"])
    spec = spec_from_file_location("frozen_supervisor", source)
    sup = module_from_spec(spec)
    spec.loader.exec_module(sup)
    lock = HERE / "supervisor.running"
    lock.touch(exist_ok=False)
    try:
        return supervise(sup, mode, source_tape)
    finally:
        lock.unlink()


def supervise(sup, mode, source_tape):
    sup.BASE = HERE
    sup.LOG = LOG
    sup.BEGIN = BEGIN
    prior = source_tape.read_bytes()
    if not LOG.exists():
        with LOG.open("xb") as file:
            file.write(prior)
            file.flush()
            os.fsync(file.fileno())
    assert LOG.read_bytes().startswith(prior)
    _, snapshot = sup.clocks(list(map(__import__("json").loads, prior.splitlines())))
    assert snapshot["C", "51"] == 31_278_445_600
    delta = history()
    previous = [r for r in delta if r["event"] == "reserve" and r.get("kind") == "LP"]
    if mode == "execute" and previous:
        raise PermissionError("replacement already reserved")
    if mode == "execute":
        ready = [r for r in delta if r["event"] == "replacement_preflight_pass" and r["versions"] == versions()]
        if len(ready) != 1:
            raise PermissionError("actual entry dependency and empty tests must pass")
    runner = sup.child

    def child(pack, sub, run, name, args, deadline, parent=None, env=None):
        assert (pack, sub) == ("C", "51")
        limit = {"timeout": 3.5, "execute": 25.0}.get(mode)
        if limit is not None:
            deadline = min(deadline, tick() + int(limit * 1e9))
        actual = runner(pack, sub, run, name, args, deadline, parent, dict(env or {},
                        LIMIT_NS=str(deadline), SLOT_AUTH=AUTH if mode == "execute" else "",
                        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"))
        if actual["termination"]:
            records = [r for r in sup.ledger() if r["run"] == run]
            returned = {r["id"] for r in records if r["event"] == "return"}
            for r in records:
                if r["event"] == "reserve" and r["id"] not in returned:
                    sup.append("aborted_reserved", pack, sub, run, id=r["id"], kind=r["kind"],
                               slot=r["slot"], key=r["key"], reason="outer supervisor killed worker tree")
        return actual

    sup.child = child
    sys.argv = [sys.argv[0], "C", "51", *(["deliver.py"] if mode == "report" else ["entry.py", mode])]
    return sup.main()


if __name__ == "__main__":
    raise SystemExit(main())