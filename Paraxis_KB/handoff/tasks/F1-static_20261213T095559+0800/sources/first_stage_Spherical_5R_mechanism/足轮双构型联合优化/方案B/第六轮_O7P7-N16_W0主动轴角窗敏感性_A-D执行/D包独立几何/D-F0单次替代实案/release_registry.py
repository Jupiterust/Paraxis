"""Fingerprint the authorized replacement production entry and its frozen dependencies."""
from pathlib import Path

from meter_d import HERE,OLD,B,ARCHIVE,sha,parse

REPAIR=ARCHIVE/"D-F0接口补正验收"
AUTH_SHA="369066A518814F99F6D67AD6CC4A2346FD498C7416B15C706E0EA2DE90FF4406"
REVIEW_SHA="37FEEC58F34AF3DED3B6D2FD0C03A62F9733842C97EA18E295B158C0C37A381D"
REPAIR_MANIFEST="BC80B03AFB556251D74B85DBE3E6624AF1DB0016E02AEE7FA079D4A657941DDC"
REPAIR_TAPE="3F48C7534810E872B3CCECF6CF0380392968589442A183E8BC94BC0A3E8D5C29"
REPAIR_TAIL="803E068ABA0CBB0A6BB06084C965D0022757D54EB37FB014A45B2F05EE41D85A"
OLD_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
D_SOURCE_SHA="942ADFB0306E5C869066D7ACB1DED42CCC03BE5E4379C8FB7B53FD118A252C36"
BOUNDS_SHA="86F2FDDEB6591032DCA0A46085C0A6173DE8506D78E1AD696C505F44B95DA7F0"

def register():
    original_manifest=OLD/"交付指纹.json"
    assert sha(original_manifest.read_bytes())==OLD_MANIFEST
    fixed=[
        (OLD/"D-F0单次替代显式几何评价_JP原始执行授权登记.md",AUTH_SHA),
        (OLD/"分析Agent1_D-F0接口补正与替代实案槽_审核意见_v1.0.md",REVIEW_SHA),
        (REPAIR/"交付指纹.json",REPAIR_MANIFEST),
        (REPAIR/"D-F0接口补正持久流水.jsonl",REPAIR_TAPE),
        (REPAIR/"尾段持久回执.json",REPAIR_TAIL),
        (ARCHIVE/"d_sources.py",D_SOURCE_SHA),
        (B/"closed_error.py",BOUNDS_SHA),
        (OLD/"supervisor.py",parse(original_manifest)["supervisor.py"]["sha256"]),
    ]
    originals={}
    for path,expected in fixed:
        b=path.read_bytes()
        if sha(b)!=expected:
            raise ValueError(f"approved source differs: {path}")
        originals[str(path)]=dict(bytes=len(b),expected_sha256=expected,observed_sha256=sha(b))
    manifest=parse(REPAIR/"交付指纹.json")
    for name,info in manifest.items():
        b=(REPAIR/name).read_bytes()
        if info!=dict(bytes=len(b),sha256=sha(b)):
            raise ValueError(f"reviewed repair file differs: {name}")
    for name in ("d_handoff.py","independent_geometry.py"):
        if sha((HERE/name).read_bytes())!=manifest[name]["sha256"]:
            raise ValueError(f"productive {name} differs from the approved repair")
    active={}
    for name in ("entry_d_replacement.py","d_handoff.py","independent_geometry.py","meter_d.py",
                 "release_registry.py","supervise_replacement.py"):
        b=(HERE/name).read_bytes()
        active[name]=dict(bytes=len(b),sha256=sha(b))
    return dict(active=active,frozen=originals,reviewed_repair_entries=len(manifest),
                reviewed_candidate_sha256=manifest["entry_d_candidate.py"]["sha256"],
                reviewed_meter_sha256=manifest["meter_d.py"]["sha256"],authorized_key="D-F0",
                previous_slot_id="7198dff5ae804469ab73afbcbb0b0a70",authorized_slots=1,max_slot_seconds=120,
                prior_D_common_seconds=26.4591172,max_common_seconds=900,
                other_geometry_and_static_closed=True)
