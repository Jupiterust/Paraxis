"""Persistent subcall reservation bound to one authorized external slot."""
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter_ns
from uuid import uuid4


class Denied(RuntimeError):
    pass


POLICY = {
    "planar_inverse": 8,
    "lower_closed": 8,           # one bilateral lower construction per bracket
    "proxy_from_points": 8,      # arithmetic on the returned bracket, no geometry reentry
    "analytic_state": 1,         # no configuration evaluation within it
    "n16_inverse": 2,            # one per physical side
    "n16_proxy": 2,              # one per physical side
    "difference": 0,
    "unscoped_lower": 0,
    "legacy_proxy": 0,
    "legacy_state": 0,
    "root": 0,
    "LP": 0,
}
CAP_NS = 120_000_000_000


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest().upper()


def rows(path):
    p = Path(path)
    return [json.loads(s) for s in p.read_text(encoding="utf8").splitlines()] if p.exists() else []


class Tape:
    def __init__(self, path):
        self.path = Path(path)

    def event(self, name, **payload):
        row = dict(event=name, clock_ns=perf_counter_ns(), pid=os.getpid(), **payload)
        with self.path.open("a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
            f.flush()
            os.fsync(f.fileno())
        if row not in rows(self.path):
            raise Denied("persistent reservation/result did not read back")
        return row


class Slot:
    """Only an outer supervisor can start a slot; workers attach by ID."""
    @staticmethod
    def start(tape, slot_id, source_sha, physical_key_sha, deadline_ns, mode):
        if mode != "empty":
            raise Denied("补正待审，禁止启动实案槽")
        if any(e.get("slot") == slot_id for e in rows(tape.path)):
            raise Denied("outer slot already opened")
        deadline = min(deadline_ns, perf_counter_ns() + CAP_NS)
        if deadline <= perf_counter_ns():
            raise Denied("outer deadline expired")
        return tape.event("outer_start", slot=slot_id, source_sha=source_sha,
                          key_sha=physical_key_sha, deadline_ns=deadline, mode=mode)

    def __init__(self, tape, slot_id, source_sha):
        self.tape = tape
        es = rows(tape.path)
        found = [e for e in es if e["event"] == "outer_start" and e["slot"] == slot_id]
        if len(found) != 1 or found[0]["source_sha"] != source_sha or found[0]["mode"] != "empty":
            raise Denied("outer authorization missing")
        if any(e["event"] == "outer_end" and e["slot"] == slot_id for e in es):
            raise Denied("outer slot is closed")
        self.slot_id = slot_id
        self.source_sha = source_sha
        self.key_sha = found[0]["key_sha"]
        self.deadline = found[0]["deadline_ns"]
        self.active = []

    def count(self, e, kind):
        return [x for x in e if x["event"] == "reserve" and x["slot"] == self.slot_id and x["kind"] == kind]

    @contextmanager
    def reserve(self, kind, stage, detail=None):
        es = rows(self.tape.path)
        prior = self.count(es, kind)
        cap = POLICY.get(kind, 0)
        ended = any(r["event"] == "outer_end" and r["slot"] == self.slot_id for r in es)
        duplicate = any(r["stage"] == stage for r in prior)
        reason = ("deadline" if perf_counter_ns() >= self.deadline else
                  "outer_closed" if ended else "kind_limit" if len(prior) >= cap else
                  "duplicate_stage" if duplicate else None)
        if reason:
            self.tape.event("reject", slot=self.slot_id, kind=kind, stage=stage, reason=reason,
                            used=len(prior), cap=cap)
            raise Denied(f"{kind}/{stage}: {reason}")
        tok = uuid4().hex
        self.tape.event("reserve", slot=self.slot_id, id=tok, kind=kind, stage=stage,
                        key_sha=self.key_sha, source_sha=self.source_sha, add=detail,
                        parent_id=self.active[-1] if self.active else self.slot_id,
                        available_after=cap - len(prior) - 1,
                        remaining_ns=self.deadline - perf_counter_ns())
        self.active.append(tok)
        out = "ok"
        try:
            yield tok
        except BaseException as e:
            out = f"{type(e).__name__}: {e}"
            raise
        finally:
            if self.active.pop() != tok:
                raise Denied("operation stack corrupted")
            self.tape.event("return", slot=self.slot_id, id=tok, kind=kind, stage=stage, status=out)

    def blocked(self, kind, stage, *args, **kwargs):
        with self.reserve(kind, stage):
            raise AssertionError("a zero-quota operation should never start")
