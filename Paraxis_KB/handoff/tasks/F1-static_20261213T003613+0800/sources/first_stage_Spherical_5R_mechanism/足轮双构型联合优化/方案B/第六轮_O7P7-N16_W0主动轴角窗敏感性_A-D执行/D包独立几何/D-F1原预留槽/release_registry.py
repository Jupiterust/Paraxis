"""Bind the one original F1 reservation to the approved completed D-F0."""
from meter_d import HERE,OLD,B,ARCHIVE,sha,parse

F0=ARCHIVE/"D-F0单次替代实案"
AUTH_SHA="1E6D87CCEFBF20093271A4B0BC8043D488A6B34E4DE353C99E19D398BD84A356"
REVIEW_SHA="B57B8AD33D4E712CC896B6F6C6C848E763AC2FB88EF6C527C37FDC3706842B3C"
F0_MANIFEST="06C28006C76A4B5C312BDA9A910713ECFF57F5C826B4280550A09BB698A86C44"
F0_TAPE="4B95B92FC235D92B2D50F2369B2DB782C02B400CFE8D6361C435308BD550A6E3"
F0_TAIL="1ADFE3CBD7CC617CCF268D5C1B12C3F535E2743BD199F765C5FEF4D9D20FBF9A"
F0_VERDICT="4FFE4426DF78E44C917AF9B31CC0ED4A259243DBE310CBAB69473547BB44EB12"
OLD_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
D_SOURCE_SHA="942ADFB0306E5C869066D7ACB1DED42CCC03BE5E4379C8FB7B53FD118A252C36"
BOUNDS_SHA="86F2FDDEB6591032DCA0A46085C0A6173DE8506D78E1AD696C505F44B95DA7F0"

def register():
    original_manifest=OLD/"交付指纹.json"
    assert sha(original_manifest.read_bytes())==OLD_MANIFEST
    fixed=[
        (OLD/"D-F1原预留槽单次独立几何_JP原始执行授权登记.md",AUTH_SHA),
        (OLD/"分析Agent1_替代D-F0独立几何结项与D-F1放行意见_v1.0.md",REVIEW_SHA),
        (F0/"交付指纹.json",F0_MANIFEST),
        (F0/"D-F0替代槽持久流水.jsonl",F0_TAPE),
        (F0/"尾段持久回执.json",F0_TAIL),
        (F0/"D-F0_独核裁定.json",F0_VERDICT),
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
    manifest=parse(F0/"交付指纹.json")
    for name,info in manifest.items():
        b=(F0/name).read_bytes()
        if info!=dict(bytes=len(b),sha256=sha(b)):
            raise ValueError(f"reviewed D-F0 archive differs: {name}")
    for name in ("d_handoff.py","independent_geometry.py"):
        if sha((HERE/name).read_bytes())!=manifest[name]["sha256"]:
            raise ValueError(f"productive {name} differs from D-F0 verified implementation")
    if not parse(F0/"D-F0_独核裁定.json")["passed"]:
        raise PermissionError("D-F0 geometry clearance has not passed")
    active={}
    for name in ("entry_d_f1.py","d_handoff.py","independent_geometry.py","meter_d.py",
                 "release_registry.py","supervise_f1.py"):
        b=(HERE/name).read_bytes()
        active[name]=dict(bytes=len(b),sha256=sha(b))
    return dict(active=active,frozen=originals,reviewed_F0_entries=len(manifest),
                F0_entry_sha256=manifest["entry_d_replacement.py"]["sha256"],
                F0_meter_sha256=manifest["meter_d.py"]["sha256"],authorized_key="D-F1",
                prior_F0_final_sha256=F0_VERDICT,authorized_slots=1,max_slot_seconds=120,
                prior_D_common_seconds=38.0038591,max_common_seconds=900,
                other_geometry_and_static_closed=True)
