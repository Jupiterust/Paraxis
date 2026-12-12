"""Seal the one original D-F1 result without any new geometry or solves."""
from collections import Counter
import csv
import os

from meter_d import HERE,LOG,AUTH,SHARED_F0,CAP,events,op,parse,sha,write
from release_registry import F0,F0_MANIFEST,F0_TAPE,register


def checked(name,digest):
    p=HERE/name
    assert sha(p.read_bytes())==digest,name
    return parse(p)


def output(name,body):
    with (HERE/name).open("w",encoding="utf8",newline="\n") as f:
        f.write(body)
        f.flush()
        os.fsync(f.fileno())


def main():
    base=(F0/"D-F0替代槽持久流水.jsonl").read_bytes()
    assert sha(base)==F0_TAPE and LOG.read_bytes().startswith(base)
    rows=events()
    r=rows[len(base.splitlines()):]
    assert all(x["pack"]=="D" and x["sub"]=="common" for x in r)
    assert not any(x["event"] in ("D-F0_pass","meter_fault") for x in r)
    assert not any(x["event"]=="reserve" and x.get("kind") in ("LP","root") for x in r)
    one,=[x for x in r if x["event"]=="reserve" and x.get("kind")=="D_explicit"]
    assert one["key"]=="D-F1" and one["variant"]=="original_reserved_F1" and one["authorization_sha256"]==AUTH
    assert one["shared_F0_verdict_sha256"]==SHARED_F0
    done={x["id"]:x for x in r if x["event"] in ("return","aborted_reserved")}
    slot=one["id"]
    completed=done[slot]
    sub=[x for x in r if x["event"]=="reserve" and x.get("parent_id")==slot]
    spent=(completed["at_ns"]-one["at_ns"])/1e9
    assert spent<=120 and Counter(x["kind"] for x in sub)==Counter(CAP)
    lock,=[x for x in r if x["event"]=="D_raw_lock" and x.get("parent_id")==slot]
    err,=[x for x in sub if x["kind"]=="closure_error"]
    cmp,=[x for x in r if x["event"]=="D_f1_B_compared_after_raw"]
    reg,=[x for x in r if x["event"]=="D_f1_registered"]
    registered=checked("D-F1正式入口指纹登记.json",reg["evidence"])
    assert register()==registered
    inp,=[x for x in r if x["event"]=="D_f1_inputs_pass"]
    entry=checked("D原生输入与入口验收.json",inp["evidence"])
    assert inp["evidence"]==one["input_sha"] and entry["versions"]==registered["active"]
    assert lock["at_ns"] < err["at_ns"] < done[err["id"]]["at_ns"] < cmp["at_ns"] < completed["at_ns"]
    assert all(done[x["id"]]["status"]=="success" for x in sub)
    raw=checked(lock["raw_file"],lock["raw_sha256"])
    assert raw["geometry_passed"] is False and raw["synthetic"] is False and len(raw["twelve_axis_deg"])==12
    certified,=[x for x in r if x["event"]=="D-F1_pass"]
    v=checked("D-F1_独核裁定.json",certified["evidence"])
    assert v["passed"] and not v["issues"] and v["raw_sha256"]==lock["raw_sha256"]
    assert completed["status"]=="success"
    identity=v["F0_identity"]
    assert max(identity["body_max_abs_m_and_rad"],identity["left_foot_max_abs_m"],
               identity["sole_rotation_matrix_max_abs"])<1e-13
    for x,y in zip(identity["right_foot_shift_m"],[.016,0.,-.005]):
        assert abs(x-y)<1e-13
    prior=next(x["prior_sub_ns"]/1e9 for x in r if x["event"]=="pack_start")
    cum=next(x["cumulative_ns"]/1e9 for x in r if x["event"]=="pack_end" and x["run"]==one["run"])
    assert prior==38.0038591 and cum<900
    assert sha((F0/"交付指纹.json").read_bytes())==F0_MANIFEST
    for n,z in parse(F0/"交付指纹.json").items():
        b=(F0/n).read_bytes()
        assert z==dict(bytes=len(b),sha256=sha(b))
    geometry={}
    for w in (49,50,51):
        part=v["axis_margin"][str(w)]
        geometry[str(w)]=dict(min_interval_deg=part["min_interval"],
                   out_axes=[ax for ax,c in zip(raw["axis_order"],part["verdict"]) if c=="outside"],
                   indeterminate_axes=[ax for ax,c in zip(raw["axis_order"],part["verdict"]) if c=="indeterminate"])
    assert geometry["49"]["out_axes"]==["R_M1","R_M4"] and not geometry["49"]["indeterminate_axes"]
    assert not geometry["51"]["out_axes"] and geometry["51"]["min_interval_deg"][0]>0
    write("D-F1原预留槽计量账.json",dict(authorization_sha256=AUTH,shared_F0_verdict_sha256=SHARED_F0,
          F1_reserve=one,F1_return=completed,slot_wall_s=spent,preceding_common_s=prior,
          common_after_geometry_s=cum,common_cap_s=900,slot_cap_s=120,c_d_lp=0,numerical_roots=0,
          new_cad=0,new_pose_keys=0,new_budgets=0,count_D_F1_original=1,round_solve_total=12523,
          remaining=11477,raw_lock=lock,error_reserve=err,error_return=done[err["id"]],B_compare=cmp,
          final_pass=certified,preflight=inp,raw_sha256=lock["raw_sha256"],verdicts=geometry))
    with (HERE/"D-F1十二轴与双窗裁定.csv").open("w",encoding="utf-8-sig",newline="") as f:
        table=csv.writer(f)
        table.writerow(["轴","有符号角_deg","49下界_deg","49上界_deg","49裁定",
                        "51下界_deg","51上界_deg","51裁定","50历史下界_deg","50历史上界_deg","50历史裁定"])
        zh=dict(within="入窗",outside="超窗",indeterminate="未决")
        for n,(ax,val) in enumerate(zip(raw["twelve_axis_order"],raw["twelve_axis_deg"])):
            value=[]
            for w in (49,51,50):
                part=v["axis_margin"][str(w)]
                value+=( [part["lo"][n],part["hi"][n],zh[part["verdict"][n]]] if n<8 else ["","",""] )
            table.writerow([ax,val,*value])
        f.flush()
        os.fsync(f.fileno())
    q=v["comparison"]
    z=raw["physical_sole_gap_m"]
    inter=lambda w: "["+"，".join(f"{x:+.9f}°" for x in geometry[str(w)]["min_interval_deg"])+"]"
    report=f"""# Paraxis W0 · 原预留 D-F1 单次独立几何审核

**右足 +16 mm 归档落点在 ±51° 数学窗下通过独立几何。用同一帧判定，±49° 数学窗下 R_M1、R_M4 明确超窗。** 本轮停在几何审核，51 组四个静力 LP 保持关闭。

## 同一姿态的双窗裁定

| 数学主动角窗 | 八腿轴最小保守余量 | 裁定 |
|---|---:|---|
| ±49° | {inter(49)} | R_M1、R_M4 超窗 |
| ±51° | {inter(51)} | 八腿轴均入窗 |
| 历史 ±50° 对照 | {inter(50)} | R_M1 超窗，按历史数学筛查顺序复判 |

控制轴 **R_M1 = {raw['twelve_axis_deg'][4]:+.12f}°**，另一超 49° 轴 **R_M4 = {raw['twelve_axis_deg'][7]:+.12f}°**。四条 N16 曲柄按独立物理外向轴和 E0 基准登记。[八腿轴逐轴裁定和四曲柄](D-F1十二轴与双窗裁定.csv)

F0 身位和左足足印逐值一致。相对悬空 F0，物理右足在世界坐标移动 +16 mm／0 mm／−5 mm，两足材料点最低高度为 **{1000*z[0]:.6f}／{1000*z[1]:.6f} mm**。四轮最小对地净空的保守下界为 **{1000*v['min_wheel_gap_lower_m']:.6f} mm**。对 B 同帧的八腿轴、θ、N16 曲柄最大差分别为 **{q['leg_deg']:.3e}°、{q['theta_deg']:.3e}°、{q['n16_deg']:.3e}°**，足板材料点一致，轮材料点最大差 **{q['wheel_contact_points_m']:.3e} m**。装配支、固定材料与原独立几何硬行通过。实际机械限位、落足承载及从 F0 到 F1 的连续运动尚待验证。[独立原量](D-F1_独立原始几何.json) · [独核裁定](D-F1_独核裁定.json)

## 验收、计量与停点

正式入口和共用模块登记了指纹，完成空预占、限额、封存键和进程树超时终止复验。登记 **{inp['source_count']} 项**来源。底层逐次预占，D 原始十二轴及材料点先锁定，随后执行误差传播和 B 对照。原量文件的 SHA-256 为 {lock['raw_sha256']}。通过结论单独保存在独核裁定中。[正式入口指纹](D-F1正式入口指纹登记.json) · [空验与冻结来源](D原生输入与入口验收.json)

原 D-F1 槽只执行一次，用时 **{spent:.7f} 秒**。D 共用时钟从 **{prior:.7f} 秒**累计至本次实案完成后的 **{cum:.7f} 秒**，合卷与尾段另由原监督器计入。原 D-F0 失败槽及替代通过槽均保留。本次新增授权额度 **0**，求根、静力 LP 和 CAD **0 次**，D-49 仍封存。数学总账仍为 **12,523／24,000 次**，剩余 **11,477 次**。提交审核，所有静力槽仍关闭。[原预留槽计量账](D-F1原预留槽计量账.json) · [持久流水](D-F1原预留槽持久流水.jsonl) · [尾段回执](尾段持久回执.json)
"""
    output("联合审核报告.md",report)
    manifest={}
    for p in sorted(HERE.iterdir()):
        if p.is_file() and not p.name.endswith((".stdout.txt",".stdout.stderr.txt")) and p.name not in (
                LOG.name,"交付指纹.json","尾段持久回执.json"):
            b=p.read_bytes()
            manifest[p.name]=dict(bytes=len(b),sha256=sha(b))
    write("交付指纹.json",manifest)

if __name__=="__main__":
    with op("D_f1_report","close original F1 slot and keep LP sealed"):
        main()
