"""Validated D handoff. Raw evidence is committed before uncertainty or comparison."""
import math
from pathlib import Path

import numpy as np

from meter_d import HERE, log, parse, sha, write

LEG_ORDER=("L","R")
LEG_AXES=tuple(f"{side}_M{k}" for side in LEG_ORDER for k in range(1,5))
N16_AXES=tuple(f"{side}_N16_{k}" for side in LEG_ORDER for k in range(1,3))
WHEELS=("WM-L","WA-L","WM-R","WA-R")
SCHEMA="w0-d-raw-interface/1.1"


def finite_array(value,shape,field):
    a=np.asarray(value,dtype=np.float64)
    if a.shape!=shape:
        raise ValueError(f"{field}: expected {shape}, received {a.shape}")
    if not np.isfinite(a).all():
        raise ValueError(f"{field}: requires finite numbers")
    return a


def positions(frame,part):
    """Create the exact unbatched/batched fields expected by frozen bounds()."""
    legs=frame["frames"]
    if tuple(leg.get("side") for leg in legs)!=LEG_ORDER:
        raise ValueError("normal leg order: expected physical L,R exactly once")
    xyz=finite_array([leg["xyz"] for leg in legs],(2,6,3),"xyz order L,R")
    n=finite_array([leg["n"] for leg in legs],(2,3),"normals order L,R")
    if not np.allclose(np.linalg.norm(n,axis=1),1.,rtol=0.,atol=1e-10):
        raise ValueError("normals L,R are not unit vectors")
    world=finite_array(frame["world_R"],(3,3),"world_R")
    feet=finite_array(frame["target"],(2,3),"target foot order L,R")
    normal_batch=np.ascontiguousarray(n[None,:,:])
    return dict(xyz=xyz,q=finite_array(part["q"],(2,2,2),"q physical L,R"),
                hip=finite_array(frame["origins"],(2,3),"hip physical L,R"),
                gg=dict(world_R=np.ascontiguousarray(world[None,:,:]),
                        feet=np.ascontiguousarray(feet[None,:,:]),norm=normal_batch))


def build_raw(physical_key,source,body,footprint,orientation,board,frame,driver,cranks,wheels,lower,
              *,synthetic=False):
    """Payload with an explicit ordered twelve-axis vector and contact material."""
    legs=finite_array(driver["signed_deg"],(8,),"eight leg axes")
    if set(cranks)!=set(LEG_ORDER):
        raise ValueError("exactly one N16 record per physical side is required")
    axes=np.concatenate((legs,*[finite_array(cranks[s]["physical_deg"],(2,),f"{s} N16")
                                for s in LEG_ORDER]))
    if tuple(w["wheel"] for w in wheels)!=WHEELS:
        raise ValueError("wheel material order must be WM-L, WA-L, WM-R, WA-R")
    for wheel in wheels:
        pts=np.asarray(wheel["contact_xyz_m"])
        if pts.ndim!=2 or pts.shape[1:]!=(3,) or len(pts)==0 or not np.isfinite(pts).all():
            raise ValueError(f"{wheel['wheel']}: invalid wheel material")
    board=np.asarray(board,dtype=np.float64)
    if (board.ndim!=3 or board.shape[0]!=2 or board.shape[-1]!=3 or
            board.shape[1]<3 or not np.isfinite(board).all()):
        raise ValueError("invalid sole material L,R")
    return dict(schema=SCHEMA,physical_key=physical_key,synthetic=synthetic,geometry_passed=False,
                evidence_level="raw_before_uncertainty_and_comparison",
                original_source=source,physical_leg_order=LEG_ORDER,world_coordinates="XYZ in metres",
                normal_array_order=("batch","physical_leg_L_R","world_XYZ"),
                axis_order=LEG_AXES,n16_channel_order=N16_AXES,twelve_axis_order=LEG_AXES+N16_AXES,
                twelve_axis_deg=axes,original_body=finite_array(body,(6,),"body"),
                footprint_world=finite_array(footprint,(2,3),"footprint"),
                foot_plate_R=finite_array(orientation,(2,3,3),"sole orientation"),material_world=board,
                geom=frame,spherical=driver,cranks=cranks,wheels=wheels,lower_proxies=lower,
                physical_sole_gap_m=board[:,:,2].min(axis=1),shared_component_proxy=True)


def reopen_raw(name,expected):
    path=HERE/name
    if sha(path.read_bytes())!=expected:
        raise ValueError(f"{name}: raw geometry SHA-256 changed")
    card=parse(path)
    if card.get("schema")!=SCHEMA or card.get("geometry_passed") is not False:
        raise ValueError("raw card may not contain a passed geometry verdict")
    return card


def persist_then_error(slot,name,record,frame,driver,orientation,design,error):
    """Production sequence used by both the guarded candidate and synthetic tests."""
    if not slot.parent or slot.key!=record["physical_key"]:
        raise PermissionError("raw evidence requires the matching reserved slot")
    if bool(record["synthetic"])!=slot.empty:
        raise PermissionError("raw evidence and slot have different authorization")
    if name!=f"{slot.key}_独立原始几何.json" or (HERE/name).exists():
        raise PermissionError("raw evidence filename already used or outside its reserved key")
    digest=write(name,record)
    reopen_raw(name,digest)
    lock_event="D_synthetic_raw_lock" if slot.empty else "D_raw_lock"
    block_event="D_synthetic_error_blocked" if slot.empty else "D_error_blocked"
    log(lock_event,key=slot.key,raw_file=name,raw_sha256=digest,parent_id=slot.parent)
    try:
        with slot.measure("closure_error","per-axis and tire supporting height upper envelopes"):
            closure=float(frame["closure_m"])
            if not math.isfinite(closure) or closure<0.:
                raise ValueError("closure must be finite and nonnegative")
            state=dict(st=positions(frame,driver),closure_m=closure,
                       orientation=finite_array(orientation,(2,3,3),"sole orientation"))
            bound=error(state,design)
    except Exception as exc:
        reopen_raw(name,digest)
        log(block_event,key=slot.key,raw_sha256=digest,parent_id=slot.parent,
            geometry_passed=False,issue=f"{type(exc).__name__}: {exc}")
        raise
    return digest,bound
