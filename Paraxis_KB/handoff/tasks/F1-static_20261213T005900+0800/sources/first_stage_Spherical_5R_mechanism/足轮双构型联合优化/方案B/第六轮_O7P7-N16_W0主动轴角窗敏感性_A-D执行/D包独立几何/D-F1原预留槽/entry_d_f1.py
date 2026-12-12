from collections import Counter
import ctypes
from ctypes import wintypes
import math
import os
import subprocess
import sys
from time import sleep

import numpy as np
from scipy.spatial.transform import Rotation

from meter_d import HERE,OLD,B,CAP,Slot,parse,ready,op,log,events,sha,write
from d_handoff import build_raw,persist_then_error,reopen_raw
from release_registry import F0, F0_VERDICT, register
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from d_sources import Source,base_inputs,proxy_functions
from independent_geometry import Design,LABELS,POINTS,Rx,Ry,four_updates,upper,crank,material_wheels,lower_proxy


def versions():
    artifact=HERE/"D-F1正式入口指纹登记.json"
    logged=[r for r in events() if r["event"]=="D_f1_registered"]
    if not logged or sha(artifact.read_bytes())!=logged[-1]["evidence"]:
        raise PermissionError("final entry fingerprint registration missing")
    stored=parse(artifact)
    if register()!=stored:
        raise PermissionError("final entry/supporting sources differ from registration")
    return stored["active"]


def registration():
    with op("D_f1_register","JP authorization, entry and sources"):
        proof=write("D-F1正式入口指纹登记.json",register())
        log("D_f1_registered",evidence=proof)
        print("D-F1 original entrance fingerprint",proof)


def exited(pid):
    kernel=ctypes.WinDLL("kernel32",use_last_error=True)
    kernel.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD]
    kernel.OpenProcess.restype=wintypes.HANDLE
    kernel.WaitForSingleObject.argtypes=[wintypes.HANDLE,wintypes.DWORD]
    kernel.WaitForSingleObject.restype=wintypes.DWORD
    kernel.CloseHandle.argtypes=[wintypes.HANDLE]
    h=kernel.OpenProcess(0x00100000,False,pid)
    if not h:
        return ctypes.get_last_error()==87
    try:
        return kernel.WaitForSingleObject(h,3000)==0
    finally:
        kernel.CloseHandle(h)


def dry(mode):
    with Slot("D-empty-"+mode,sha(b"empty"),empty=True).open() as slot:
        if mode=="timeout":
            with slot.measure("circle_frame","dummy-child"):
                p=subprocess.Popen([sys.executable,"-c","import time; time.sleep(90)"],creationflags=0x08000000)
                log("dummy_child",child_pid=p.pid,versions=versions())
                sleep(90)
            return
        for kind,count in CAP.items():
            for k in range(count):
                with slot.measure(kind,str(k)):
                    r=events()[-1]
                    assert r["event"]=="reserve" and r["kind"]==kind and r["parent_id"]==slot.parent
            try:
                with slot.measure(kind,"excess"):
                    raise AssertionError("over quota primitive started")
            except PermissionError:
                pass
        for kind in ("legacy_geometry","difference","root","LP"):
            try:
                with slot.measure(kind,"zero quota"):
                    raise AssertionError("zero quota primitive started")
            except PermissionError:
                pass
        for k in ("D-F0","D-F1","D-49"):
            try:
                with Slot(k,sha(b"forbidden")).open():
                    raise AssertionError("unarmed or sealed key opened")
            except PermissionError:
                pass
        with Slot("D-empty-debit",sha(b"controlled failure"),empty=True).open() as test:
            try:
                with test.measure("crank_closure","charged"):
                    raise ValueError("controlled empty failure")
            except ValueError:
                pass
            try:
                with test.measure("crank_closure","charged"):
                    raise AssertionError("failed operation was credited back")
            except PermissionError:
                pass
    write("D空验回执.json",dict(versions=versions(),physical_geometry=0,math_calls=0))
    log("D_dry_pass",versions=versions())


def inputs():
    r=events()
    sv=versions()
    empty=[x for x in r if x["event"]=="D_dry_pass" and x["versions"]==sv]
    held=[x for x in r if x["event"]=="dummy_child" and x["versions"]==sv]
    if not empty or not held:
        raise PermissionError("current executable not dry-tested")
    last=held[-1]
    kill=next(x for x in r if x["run"]==last["run"] and x["event"]=="exit")
    if (not kill["termination"] or kill["termination"]["code"]!=0 or
            not all(exited(k) for k in (last["child_pid"],kill["pid"]))):
        raise PermissionError("official watchdog did not kill the empty tree")
    with op("D_f1_read","frozen F1 source and common direct/transitive registry"):
        source=Source()
        data=base_inputs(source)
        funcs=proxy_functions(source)
        assert len(funcs)==3 and set(data["seeds"])=={"L","R"}
        proof=write("D原生输入与入口验收.json",dict(versions=sv,dependencies=source.ledger,
                     dry_reservation_run=empty[-1]["run"],timeout_run=last["run"],
                     stopped_pids=[kill["pid"],last["child_pid"]],source_count=len(source.ledger),
                     input_data=data,
                     shared_proxy=["differential.py pure SDF/neutral pin helpers only",
                         "cross_geometry.py pure contact-proxy arithmetic","cpe_drive.py stateless capped 1025 subdivision",
                         "closed_error.py arithmetic bound only"],physical_geometry=0))
        log("D_f1_inputs_pass",evidence=proof,source_count=len(source.ledger),physical_key="A/F1")
        print("D ready",len(source.ledger),proof)


def diff(a,b):
    return float(np.max(abs(np.asarray(a)-np.asarray(b))))


def commit_initial(slot,key,source,body,footer,orientation,board,result,driver,needs,wheels,lower,design,error):
    raw=build_raw(key,source,body,footer,orientation,board,result,driver,needs,wheels,lower,
                  synthetic=slot.empty)
    return persist_then_error(slot,f"{key}_独立原始几何.json",raw,result,driver,orientation,design,error)


def probe(key):
    ready()
    if key!="D-F1":
        raise PermissionError("no D-F0 or D-49 authorization")
    hist=events()
    in_pass=[r for r in hist if r["event"]=="D_f1_inputs_pass"]
    if not in_pass:
        raise PermissionError("D input preflight is closed")
    path=HERE/"D原生输入与入口验收.json"
    if sha(path.read_bytes())!=in_pass[-1]["evidence"]:
        raise PermissionError("D preflight fingerprint invalid")
    locked=parse(path)
    if locked["versions"]!=versions():
        raise PermissionError("D source code changed after preflight")
    source=Source()
    data=locked["input_data"]
    for fname,vals in locked["dependencies"].items():
        source.read(__import__("pathlib").Path(fname),vals["expected"],"verified frozen D material/assembly")
    geom,pins,error=proxy_functions(source)
    a=data["anchors"]
    i=key[2:]
    footer=np.array(a["kinds"][i]["sole"])
    body=np.array(a["pose"])
    rest=np.array(data["rest"])
    orientation=np.array(a["footorient"])
    # D-F0 is read only to prove the identity of the fixed body and left footprint.
    # It is never used to supply any endpoint of the independently reconstructed F1.
    f0_gate=F0/"D-F0_独核裁定.json"
    assert sha(f0_gate.read_bytes())==F0_VERDICT and parse(f0_gate)["passed"]
    f0_raw=F0/"D-F0_独立原始几何.json"
    assert sha(f0_raw.read_bytes())==parse(f0_gate)["raw_sha256"]
    old= parse(f0_raw)
    f0_body_delta=diff(body,old["original_body"])
    left_foot_delta=diff(footer[0],old["footprint_world"][0])
    sole_rotation_delta=diff(orientation,old["foot_plate_R"])
    right_shift=footer[1]-np.asarray(old["footprint_world"][1])
    if max(f0_body_delta,left_foot_delta,sole_rotation_delta)>1e-13 or diff(right_shift,[.016,0.,-.005])>1e-13:
        raise ValueError("D-F1 is not the authorized +16 mm contact key with the original F0 body and left foot")
    part=data["design"]
    des=Design(**part)
    bank=data["seeds"]
    vector_fields={"a","aw","nw","oC","R_native_to_comp","physical_outward","axis_sign","F","branch","L","e","o",
                  "center","v","e0_q","sole_points","board_poly_m"}
    for side in "LR":
        g=bank[side]
        for k in vector_fields:
            g[k]=np.array(g[k])
        g["neutral_joints"]={name:np.array(x) for name,x in g["neutral_joints"].items()}
        g["rail"]=[(tag,np.asarray(p),np.asarray(v),lo,hi,rr,ir) for tag,p,v,lo,hi,rr,ir in g["rail"]]
    with Slot(key,in_pass[-1]["evidence"]).open() as slot:
        result=four_updates(des,body,footer,orientation,rest,slot)
        with slot.measure("spherical_closure","all eight fixed axes"):
            driver=upper(result)
        with slot.measure("wheel_material_geometry","four loaded-neither and two sole boundaries"):
            board,wheels=material_wheels(result,des,footer,orientation,bank)
        with slot.measure("lower_proxy","exact segment projection"):
            lower=lower_proxy(result,des)
        crank_poses={}; needs={}; fdata={}
        for k,side in enumerate("LR"):
            with slot.measure("crank_closure",side):
                raw,report=crank(bank[side],result["foot_angles"][k],side)
            crank_poses[side]=raw
            needs[side]=report
            roll,pitch,_=result["foot_angles"][k]
            fdata[side]=dict(q=np.array([pitch,(1-2*k)*roll]),R=orientation[k]@Rx(roll)@Ry(pitch),
                Ep=footer[k]+orientation[k]@(.014*(np.eye(3)[2]-Rx(roll)@np.eye(3)[2])),
                actual_joints=dict(zip(POINTS,result["frames"][k]["xyz"]))|{"O":result["origins"][k]},node=None)
        for k,side in enumerate("LR"):
            peer="RL"[k]
            f=fdata[side]
            f["neighbor"]=fdata[peer]
            with slot.measure("frozen_component_proxy",side):
                proxy=geom(bank[side],f,crank_poses[side],bank[peer],n=1025)
                pin=pins(bank[side],f,crank_poses[side])
            del f["neighbor"]
            needs[side]["space"]={kk:proxy[kk] for kk in ("min_wheel","min_cpe","min_overall",
                                                                "segment_tight","structure_tight","min_side_mm")}
            needs[side]["space"]["hits"]=[r for r in proxy["axis_hits"] if r["solid_proxy_witness"]]
            needs[side]["pins"]=pin
        raw_sha,err=commit_initial(slot,key,data["geometry_seed_file"],body,footer,orientation,board,
                                   result,driver,needs,wheels,lower,des,error)
        reopen_raw(f"{key}_独立原始几何.json",raw_sha)
        h=source.compare_b(i)
        log("D_f1_B_compared_after_raw",key=key,parent_id=slot.parent,raw_sha256=raw_sha)
        bb_source=data["reference"][i]
        b_angles=h["original_angles"]
        n_angles=np.r_[needs["L"]["physical_deg"],needs["R"]["physical_deg"]]
        theta=np.asarray(driver["theta_deg"])
        if i=="F0":
            qa=bb_source["result"]["axes_deg"];th=bb_source["geometry"]["theta"];n=bb_source["result"]["N16_deg"]
            sole_src=bb_source["geometry"]["foot_R"]
        else:
            qa=bb_source["info"]["angles"];th=bb_source["info"]["theta"]
            n=[v for side in bb_source["info"]["foot"] for v in side["angle"]]
            sole_src=bb_source["info"]["sole_R"]
        h_wheels=[w["contact_xyz_m"] for w in h["wheels"]]
        compare=dict(leg_deg=diff(driver["signed_deg"],b_angles),theta_deg=diff(theta,h["theta"]),
                    n16_deg=diff(n_angles,h["N16_deg"]),leg_archive_deg=diff(driver["signed_deg"],qa),
                    theta_archive_deg=diff(theta,th),n16_archive_deg=diff(n_angles,n),
                    material_m=diff(board,h["boards"]),wheel_contact_points_m=max(diff(w["contact_xyz_m"],z) for w,z in zip(wheels,h_wheels)),
                    body_trans_m=diff(body[[0,1,5]],np.asarray(h["original_info"]["body"])[[0,1,5]]),
                    body_rotvec_rad=float(np.linalg.norm((Rotation.from_euler("xyz",body[2:5]*[1.,-1.,1.])*
                       Rotation.from_euler("xyz",np.asarray(h["original_info"]["body"])[2:5]*[1.,-1.,1.]).inv()).as_rotvec())),
                    sole_matrix=diff(orientation,h["R_sole"]),sole_archive_matrix=diff(orientation,sole_src),
                    foot_reference_m=diff(footer,h["source_key"]["sole"]))
        check_issues=[]
        if max(compare["leg_deg"],compare["theta_deg"],compare["leg_archive_deg"],compare["theta_archive_deg"])>(1e-7 if i=="F0" else 1e-6):
            check_issues.append("signed leg axes or theta fail same-key regression")
        if max(compare["n16_deg"],compare["n16_archive_deg"])>1e-6:
            check_issues.append("N16 E0 physical axis regression")
        if max(compare["material_m"],compare["wheel_contact_points_m"],compare["body_trans_m"],compare["foot_reference_m"])>1e-7:
            check_issues.append("world material, wheel, body or footprint regression")
        if max(compare["body_rotvec_rad"],compare["sole_matrix"],compare["sole_archive_matrix"])>1e-8:
            check_issues.append("world rotation regression")
        if list(LABELS)!=h["axes"] or not np.array_equal(footer[0],a["kinds"]["F0"]["sole"][0]):
            check_issues.append("original axis order or left foot changed")
        if Counter(CAP)!=slot.counts:
            check_issues.append("D under/overran frozen subcall budget")
        margins={}
        qerr=np.r_[err[0]["angle_deg"],err[1]["angle_deg"]]
        for w in (49,50,51):
            nom=w-abs(np.array(driver["signed_deg"]))
            lo,hi=nom-qerr,nom+qerr
            margins[str(w)]=dict(nom=nom,lo=lo,hi=hi,min_interval=[min(lo),min(hi)],
                                  verdict=["within" if l>=0 else "outside" if h<0 else "indeterminate"
                                           for l,h in zip(lo,hi)])
        theta_lower=float(np.min(10-abs(theta-90)-np.array([x["theta_guard_deg"] for x in err])))
        wheel_lower=[w["contact_gap_m"]-err[j//2]["wheel_guard_m"][j%2] for j,w in enumerate(wheels)]
        gap=board[:,:,2].min(axis=1)
        declared=np.array([0.,.005 if i=="F0" else 0.])
        source_rot=np.asarray(a["anchor_body"])
        body_rotation=float(np.max(abs((Rotation.from_euler("xyz",body[2:5]*[1.,-1.,1.])*
                                        Rotation.from_euler("xyz",source_rot[2:5]*[1.,-1.,1.]).inv()).as_rotvec())))
        if diff(footer,a["kinds"]["F0"]["sole"])>.020+2e-15 or diff(body[[0,1,5]],source_rot[[0,1,5]])>.020 or math.degrees(body_rotation)>3:
            check_issues.append("signed original position or orientation bound")
        if min(wheel_lower)<=0 or theta_lower<0 or diff(gap,declared)>1e-7:
            check_issues.append("wheel gap, theta or ground material bound")
        if (min(s["sine"] for s in result["frames"])<.012 or
                min(x["min_singular"] for row in driver["native_axis_evidence"] for x in row)<.001 or
                result["closure_m"]>5e-5 or
                min(float(s["xyz"][:3,2].min())-g["link_z_guard_m"] for s,g in zip(result["frames"],err))<.007-5e-5):
            check_issues.append("original closed branch, support-link height or transmission margin")
        ankle=np.abs(np.rad2deg(result["foot_angles"]))
        if np.any(ankle>[30.,110.,.05]):
            check_issues.append("original ankle axes out of window")
        if any(x["space"]["hits"] or (x["space"]["min_side_mm"] is not None and x["space"]["min_side_mm"]<=0.)
               for x in needs.values()):
            check_issues.append("original named rod/tire/component proxy condition")
        hardwin="49" if i=="F0" else "51"
        if margins[hardwin]["min_interval"][0]<0:
            check_issues.append("selected mathematical window not certified")
        if compare["foot_reference_m"]>1e-7 or min(x["non_DP_min_m"] for x in lower)<-1e-7:
            check_issues.append("lower rod frozen envelope other than DP marker")
        verdict=dict(key=key,passed=not check_issues,issues=check_issues,comparison=compare,axis_margin=margins,
                       min_wheel_gap_lower_m=min(wheel_lower),wheel_lower_by_name={w["wheel"]:g for w,g in zip(wheels,wheel_lower)},
                       theta_guarded_margin_deg=theta_lower,original_50_source_order="historical replay, no hard-limit inference",
                       historical_50_rejection_axes=[LABELS[k] for k,v in enumerate(margins["50"]["hi"]) if v<0],
                       raw_sha256=raw_sha,source_use=source.ledger,primitive_counts=slot.counts,
                       F0_identity=dict(body_max_abs_m_and_rad=f0_body_delta,left_foot_max_abs_m=left_foot_delta,
                                        sole_rotation_matrix_max_abs=sole_rotation_delta,right_foot_shift_m=right_shift,
                                        D_F0_verdict_sha256=F0_VERDICT),
                       no_mechanical_claim="mechanical hard stops, controller limits and full solid motion not evidenced")
        out=write(f"{key}_独核裁定.json",verdict)
        print(key,out,not check_issues,compare,[margins[str(w)]["min_interval"] for w in (49,50,51)],check_issues)
        if check_issues:
            raise RuntimeError(f"{key} stopped: {check_issues}")
        log(f"{key}_pass",key=key,evidence=out,parent_id=slot.parent)


def main():
    ready()
    mode,=sys.argv[1:]
    if mode=="register":
        return registration()
    if mode in ("dry","timeout"):
        return dry(mode)
    if mode=="inputs":
        return inputs()
    if mode=="D-F1":
        with op("D_f1_read",mode):
            return probe(mode)
    from meter_d import deny
    deny("only the original reserved D-F1 within current JP approval",key=mode)

if __name__=="__main__":
    main()
