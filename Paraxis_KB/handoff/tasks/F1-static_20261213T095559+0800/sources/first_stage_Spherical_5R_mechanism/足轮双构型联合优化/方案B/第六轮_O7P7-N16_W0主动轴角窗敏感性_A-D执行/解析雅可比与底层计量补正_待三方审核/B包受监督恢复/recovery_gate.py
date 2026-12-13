"""Connect the approved B slots to the unchanged outer supervisor ledger."""
from contextlib import contextmanager
import json
import os
import sys
from time import perf_counter_ns
from uuid import uuid4

from inventory import HERE, OLD, TAPE, event, sha

APPROVED = ("F0", "F1", *(f"49-{i}" for i in range(9)))
AUTH = "3F1A53481401CB0536BA743F4F7664259B5F2E3294B3C9E7FD18A5A4A0A94B54"
SLOT_CAP = {"planar_inverse":8,"lower_closed":8,"proxy_from_points":8,"analytic_state":1,
            "n16_inverse":2,"n16_proxy":2}
SIGNED = "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"


class Rejected(PermissionError):
    pass


def load_ledger():
    return [json.loads(z) for z in TAPE.read_bytes().splitlines()]


def in_run():
    return [x for x in load_ledger() if x["run"] == os.environ["R"]]


def preflight_gate():
    if os.environ.get("P") != "B" or os.environ.get("S") != "common":
        raise Rejected("only common B is open")
    r = in_run()
    if not r or r[0]["event"] != "pack_start" or r[0]["signed"] != SIGNED:
        raise Rejected("no frozen outer supervisor")
    if perf_counter_ns() >= int(os.environ["LIMIT_NS"]):
        raise Rejected("expired pack or child deadline")
    return r


def logged_denial(reason, **details):
    event("reject", issue=reason, **details)
    raise Rejected(reason)


def append_payload(name, payload):
    from inventory import append_file
    return append_file(HERE / name, payload)


class Slot:
    def __init__(self, target, sha_target, sha_input, mode="physical"):
        self.target = target
        self.key_sha = sha_target
        self.source_sha = sha_input
        self.mode = mode
        self.parent = None
        self.live = []
        self.deadline = int(os.environ["LIMIT_NS"])

    @contextmanager
    def open(self):
        preflight_gate()
        ledger = load_ledger()
        now = perf_counter_ns()
        if self.mode == "physical":
            if self.target not in APPROVED:
                logged_denial("key not in approved slots", key=self.target)
            previous = [x for x in ledger if x["event"]=="reserve" and x.get("kind")=="geom_recovery"]
            if self.target in [x["key"] for x in previous] or len(previous)>=11:
                logged_denial("physical slot already used", key=self.target)
            if self.target != "F0" and not any(x["event"]=="f0_pass" for x in ledger):
                logged_denial("F0 has not passed", key=self.target)
            expected = ["F0"] if not previous else [k for k in APPROVED if k not in [x["key"] for x in previous]]
            if not expected or expected[0] != self.target:
                logged_denial("approved slot order differs", key=self.target)
            kind = "geom_recovery"
            author = "original_same_key_retry" if self.target == "F0" else "additional_signed_key"
        else:
            kind, author = "empty_slot", "zero_research"
        self.deadline = min(self.deadline, now + 120_000_000_000)
        self.parent = uuid4().hex
        event("reserve", kind=kind,key=self.target,id=self.parent,parent_id=f"A/{self.target}",
              stage="external", authorization=author, authorized_recovery_sha=AUTH,
              physical_key_sha=self.key_sha, source_sha=self.source_sha, deadline_ns=self.deadline)
        status = "success"
        try:
            yield self
        except BaseException as exc:
            status=f"{type(exc).__name__}: {exc}"
            raise
        finally:
            event("return",kind=kind,key=self.target,id=self.parent,status=status)

    @contextmanager
    def reserve(self,kind,stage,detail=None):
        prior=[x for x in in_run() if x["event"]=="reserve" and x.get("parent_id")==self.parent
               and x.get("kind")==kind]
        cap=SLOT_CAP.get(kind,0)
        if self.parent is None or perf_counter_ns() >= self.deadline or len(prior) >= cap:
            logged_denial("no live parent, deadline or kind quota", kind=kind, stage=stage)
        if any(x["stage"]==stage for x in prior):
            logged_denial("same substage already reserved", kind=kind,stage=stage)
        token=uuid4().hex
        event("reserve",kind=kind,key=self.target,stage=stage,id=token,parent_id=self.parent,
              physical_key_sha=self.key_sha, source_sha=self.source_sha,
              remaining_kind=cap-len(prior)-1, detail=detail, deadline_ns=self.deadline)
        self.live.append(kind)
        status="success"
        try:
            yield token
        except BaseException as exc:
            status=f"{type(exc).__name__}: {exc}"
            raise
        finally:
            self.live.pop()
            event("return",kind=kind,key=self.target,stage=stage,id=token,parent_id=self.parent,status=status)

    def blocked(self,kind,stage,*args,**kwargs):
        with self.reserve(kind,stage):
            raise AssertionError("unexpected entry after explicit block")
