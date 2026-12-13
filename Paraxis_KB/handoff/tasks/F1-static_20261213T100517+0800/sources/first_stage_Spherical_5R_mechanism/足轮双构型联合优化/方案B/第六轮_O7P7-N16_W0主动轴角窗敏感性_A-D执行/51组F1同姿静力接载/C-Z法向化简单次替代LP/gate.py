"""Persistent one-slot gate for the authorized C-Z replacement."""
from contextlib import contextmanager
from pathlib import Path
from time import perf_counter_ns as tick
from uuid import uuid4
import hashlib
import json
import os

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent
OLD = ARCH.parent
REVIEWED = ARCH / "C-Z法向化简补正验收"
AUTH_FILE = OLD / "51组F1同键C-Z法向化简_单次替代LP_JP原始执行授权登记.md"
REVIEW_FILE = OLD / "分析Agent1_C-Z法向化简补正与单次替代槽_独立审核意见_v1.0.md"
AUTH = "1596D8BDB6EAC3C77D2DFFAAB6AB3D30912C79ED74A490D2E7DDD17736C2190C"
REVIEW = "DE6662F0719FD1DFA7291BCE1AE1C8E2FCDC8143831E1D22CD9AC3618584B767"
SIGN = "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
SOURCE_TAPE = "45539314508ED6E9EC8E0C205F8C8B09B35C131012A15545E537A29133FB1D14"
SOURCE_MANIFEST = "181A95ECA1A9871AAD1FC297C9C094001F775C1F2FD398D057FFF1102318F980"
OLD_MANIFEST = "3379EA306EDB77ABF1065B4ED908B56E3053519DEF706EA14E081FAC244E2434"
SUP_MANIFEST = "B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
OLD_SLOT = "6d7c27fd9691476287adbc8707d90616"
KEY = "A/F1/+16mm/W0/51"
SLOT = "C-Z-replacement"
SEALED = ("D-Z", "C-P", "D-P", "C-49", "D-49")
LOG = HERE / "C-Z替代LP持久流水.jsonl"
FILES = ("gate.py", "entry.py", "supervise.py", "deliver.py")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def obj(p):
    return json.loads(p.read_bytes())


def register_file(p, expected):
    actual = sha(p)
    if actual != expected:
        raise ValueError(f"fingerprint mismatch: {p}")
    return dict(bytes=p.stat().st_size, sha256=actual)


def tape():
    return list(map(json.loads, LOG.read_bytes().splitlines()))


def ready():
    env = os.environ
    if (env.get("P"), env.get("S")) != ("C", "51") or tick() >= int(env["LIMIT_NS"]):
        raise PermissionError("live official C/51 supervision is required")
    run = env["R"]
    starts = [r for r in tape() if r["event"] == "pack_start" and r["run"] == run]
    if len(starts) != 1 or starts[0]["signed"] != SIGN:
        raise PermissionError("official supervisor has not opened this run")


def log(event, **extra):
    env = os.environ
    event_row = dict(event=event, pack=env["P"], sub=env["S"], run=env["R"],
                     at_ns=tick(), signed=SIGN, **extra)
    with LOG.open("a", encoding="utf8", newline="\n") as stream:
        stream.write(json.dumps(event_row, ensure_ascii=False, allow_nan=False) + "\n")
        stream.flush()
        os.fsync(stream.fileno())
    if tape()[-1] != event_row:
        raise OSError("ledger did not preserve record")


def deny(reason, **extra):
    log("reject", issue=reason, **extra)
    raise PermissionError(reason)


def history():
    return tape()[len((REVIEWED / "C-Z化简补正持久流水.jsonl").read_bytes().splitlines()):]


def authorize(kind, slot, key):
    ready()
    if kind != "LP" or slot != SLOT or key != KEY:
        deny("only the authorized replacement LP is permitted", kind=kind, slot=slot, key=key)
    if os.environ.get("SLOT_AUTH") != AUTH:
        deny("the current worker has no physical LP authorization", kind=kind, slot=slot, key=key)
    if any(r["event"] == "reserve" and r.get("kind") == "LP" for r in history()):
        deny("the single replacement LP has already been reserved", kind=kind, slot=slot, key=key)


@contextmanager
def reserve(kind, slot, key, **details):
    ready()
    if kind == "LP":
        authorize(kind, slot, key)
    elif kind not in ("empty_only", "read_only", "review_close"):
        deny("operation outside the replacement scope", kind=kind, slot=slot, key=key)
    ident = uuid4().hex
    log("reserve", kind=kind, slot=slot, key=key, id=ident, **details)
    status = "returned"
    try:
        yield ident
    except BaseException as exc:
        status = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        log("return", kind=kind, slot=slot, key=key, id=ident, status=status)


def write_json(name, payload):
    p = HERE / name
    if p.exists():
        raise FileExistsError(p)
    temp = p.with_suffix(p.suffix + ".writing")

    def encode(x):
        if hasattr(x, "tolist"):
            return x.tolist()
        if isinstance(x, Path):
            return str(x)
        raise TypeError(type(x))

    with temp.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(payload, stream, indent=2, ensure_ascii=False, allow_nan=False, default=encode)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    temp.replace(p)
    obj(p)
    return sha(p)


def versions():
    return {name: sha(HERE / name) for name in FILES}


def ensure_exited(pid):
    import ctypes
    from ctypes import wintypes
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
    kernel.WaitForSingleObject.restype = wintypes.DWORD
    kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
    handle = kernel.OpenProcess(0x00100000, False, pid)
    if not handle:
        return ctypes.get_last_error() == 87
    try:
        return kernel.WaitForSingleObject(handle, 0) == 0
    finally:
        kernel.CloseHandle(handle)