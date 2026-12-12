"""Run the signed sequential endpoint and same-source continuity gates."""
from collections import Counter

import numpy as np

import setup_strict as S
import endpoint as E
import strict_model as model
from setup_strict import OUT,HIST,CERT,old,f,g,iv,P,box,save,tab,ivf,js


def original_vectors():
    with np.load(HIST/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as z:
        assert np.array_equal(z["000_L_anchors"][0],z["000_R_anchors"][0])
        n=float(z["000_L_anchors"][0,975,2])
        assert n.hex()=="-0x1.6d0023ed77c59p-43" and z["000_L_material_id"][975]==975
        assert z["000_L_capacity_N"][975]==2.
        out=dict(negative_endpoint_N=n,negative_endpoint_hex=n.hex(),ratio=list(n.as_integer_ratio()),
                 capacity_N=2.,physical_side="R",local_grid=255,
                 archived_numeric_replay=js(CERT/"端点格975精确反证及历史回放.json")["archive_numeric_unchanged"])
        save("历史E0反证只读回放.json",out)
        return z["000_L_anchors"][:2],z["000_L_targets"][:2],z["000_L_router"][0],z["000_L_world_matrix"]


def endpoints(study,c,Mf,xyz,area,name,t,sides,orig,reuse=False):
    physics=box(name,"严格装配点值、AA2质量与H目标",t,128,lambda:model.model(c,ivf(P(t))))
    passes=[]
    for j,(pack,method) in enumerate(((name,"highs-ipm"),("independent","highs-ds"))):
        version=f"{name}_R1" if not j else f"{name}_R2"
        s=f.system(study,0,"L",t)
        if reuse:
            base=np.load(OUT/(version+"_候选基向量.npy"),allow_pickle=False)
            info=dict(status=0,method=method,retained_base_unchanged=True)
        else:
            base,info=E.solve_interior(s,physics,area,pack,method,version)
        print("candidate",version,info,flush=True)
        if base is None:
            continue
        rep=E.record_candidate(version,t,base,Mf,area,xyz,info)
        aud=[]
        diff=[]
        for side in sides:
            result=box(name,f"{side} 逐格及上游传力独立回算",t,128 if side=="L" else 256,
                       lambda:E.check(rep,c,Mf,xyz,area,side))
            bounds=result.pop("force_bounds_N")
            save(version+"_"+side+"_验收.json",result)
            print("recheck",version,side,result["passed"],[l["leg_margin_lower_Nm"] for l in result["per_leg"]],flush=True)
            aud.append(result)
            diff.append(bounds)
        if len(diff)==2:
            # Both chart entries evaluate the same endpoint expression, not a geometric
            # reflection of force components. Intervals need not have identical widths.
            assert all(x["name"]==rep["name"] for x in aud)
        if not all(v["passed"] for v in aud):
            continue
        vv=diff[0]
        candidate=np.mean(vv,axis=-1)
        items=[]
        for i,g0 in enumerate(candidate):
            items.append(dict(grid=i,physical_foot="LR"[i//720],local_grid=i%720,area_mm2=int(area[i]),
                 world_centroid_m=[float(x) for x in xyz[i]],original_force_N=orig[i],new_display_force_N=g0,
                 force_enclosure_N=vv[i],difference_N=g0-orig[i]))
        tab(version+"_逐格新旧差异.csv",items)
        q=np.abs(candidate-orig)
        ind=np.unravel_index(q.argmax(),q.shape)
        at=dict(id=version,manifest=version+"_精确表示.json",orientation_audits=aud,
                max_change_N=float(q[ind]),max_change_grid=int(ind[0]),max_change_axis="XYZ"[ind[1]],
                untouched_original=True,new_grid975_force_Z_N=vv[975,2].tolist())
        passes.append(at)
    if passes:
        chosen=passes[0]
        chosen["independent_witnesses_passed"]=[v["id"] for v in passes[1:]]
        save(name+"_关口.json",chosen)
        return chosen,physics
    save(name+"_关口.json",dict(passed=False,reason="已构造的候选未全部通过包含界验收"))
    return None,physics


def target_registry(E0,mid,history):
    names=("Fx","Fy","Fz","Mx","My","Mz","physical_L_Fz","physical_L_Roll_holding_reaction")
    formulas=("0","0","147.15","147.15*CoM_y","-147.15*CoM_x","0",
              "(spring_L-spring_R-147.15*(yR-CoM_y))/(yL-yR)","spring_L")
    rows=[]
    for i,name in enumerate(names):
        units="N·m" if i in (3,4,5,7) else "N"
        row=dict(i=i,target=name,unit=units,source=formulas[i],frame="world; Mx/My/Mz about O_world; Roll about left Roll axis +X",
                 H0=E0["orientation_audits"][0]["H_intervals"][i],H1=mid["orientation_audits"][0]["H_intervals"][i],
                 old_E0=float(history[0,i]),old_mid=float(history[1,i]))
        row.update(E0_delta_bounds=[float(np.nextafter(a-row["old_E0"],-np.inf if j==0 else np.inf)) for j,a in enumerate(row["H0"])],
                   mid_delta_bounds=[float(np.nextafter(a-row["old_mid"],-np.inf if j==0 else np.inf)) for j,a in enumerate(row["H1"])])
        rows.append(row)
    save("H严格同源表达式.json",dict(schema="O7P7_H_strict_v1",entry="strict_model.model(c,t)['H']",
         exact_parameter_rule="H0 and H1 both directly evaluate common function at rational 0 and 1/2",
         branches="verified closed geometry; mirror local Roll uses r_L, -r_R; normal split from exact y pivots",
         units_origin=rows,display_only=True))
    tab("H严格目标新旧对照.csv",rows)
    return rows


def continuity(c,K,M,area,s0,s1):
    # This batch audits fixed CP-zero rows, representation and boundary compatibility.
    assert K.shape==(4320,8) and M.shape==(8,4320)
    assert np.all(K[np.repeat(area==0,3)]==0.)
    matrix=[]
    for i in range(8):
        row=[]
        for j in range(8):
            row.append(sum(P(float(x))*P(float(y)) for x,y in zip(M[i],K[:,j]) if x and y)-int(i==j))
        matrix.append(row)
    norm=max(sum(abs(x) for x in row) for row in matrix)
    assert norm<1
    needed=min(x["minimum_cell_margins"]["friction_margin_lower_N"]["friction_margin_lower_N"]
               for x in (s0,s1))
    assert needed>0
    return dict(K_shape=list(K.shape),grid_ids=list(range(1440)),invalid_material_K_rows_identically_zero=True,
         encoded_operator_inf_error_upper=float(np.nextafter(float(norm),np.inf)),K_full_column_rank=True,
         endpoints_H_defined_by="same strict_model.model evaluation at exact 0 and 1/2",
         left_correction_limit_exact_zero=True,right_correction_limit_exact_zero=True,
         function_left_limit_equals_E0_exact=True,function_right_limit_equals_mid_exact=True,
         finite_grid_strict_interior_at_both_ends=True,
         validated_claim="algebraic endpoint limit and local contact compatibility by continuity",
         cross_interval_bound_issued=False,
         justification="original branch continuous and protected from zero denominators; rational mass distribution, smooth rotations, norm/sqrt on positive domain; constant nonzero Roll y separation; strict endpoint cell/torque/CoP margins and zero-material K rows")


def impact():
    return [
      dict(item="共同 E0",scope="左右方向原起步入口",status="新副本已验收",action="采用时两方向统一换同一物理向量并回代各自起步段"),
      dict(item="左母 t=1/2 中点",scope="左母首段终点与后半段起点",status="首段新副本已验收",action="本次只重建首段同源目标/端点；若采用后段需更新起点、目标及系数并回代"),
      dict(item="右向 t=1/2 中点",scope="严格镜像路径的原独立配载",status="仅历史见证",action="保留原配载与原目标；共同E0替换需另行回代，本次不传播"),
      dict(item="原格975反证与原中点跳量",scope="旧版本原位值和原目标",status="仅历史见证",action="原证据继续适用于各自历史输入"),
    ]


def main():
    calls=S.journal("求解调用.jsonl")
    reuse=bool(calls)
    if reuse:
        assert len(calls)==2 and all(x["key"].startswith("E0_") for x in calls)
        save("构造与回代修正记录.json",dict(
             first_retry="装配目标提取时 int 常量归一化，重复的 E0 包络已计账",
             second_retry="原冻结 K 使用负接触矩的支承反力口径。首轮独立有理投影误用了正号，故回代失效。",
             recovery="修正有理投影最后一行，按原 LP 的两份原始基向量重新生成证书，新增求解 0 次",
             invalid_first_audits="首轮符号回代诊断"))
    S.pin()
    study=f.source.C.study_from_source()
    c=S.geometry_inputs(study)
    xyz,area=E.rational_grid(c)
    Mf=E.world_operator(c,xyz)
    orig,H,K,M=original_vectors()
    e0,p0=endpoints(study,c,Mf,xyz,area,"E0",0.,["L","R"],orig[0],reuse=reuse)
    result=dict(E0="通过" if e0 else "未通过",mid="未开启",K="未开启",robot_promoted=0)
    if e0:
        mid,p1=endpoints(study,c,Mf,xyz,area,"mid",.5,["L"],orig[1])
        result["mid"]="通过" if mid else "未通过"
        if mid:
            target_registry(e0,mid,H)
            q=box("K","原K及两个同源端点极限",None,128,
                lambda:continuity(c,K,M,area,e0["orientation_audits"][0],mid["orientation_audits"][0]))
            save("K两端单侧极限证书.json",q)
            tab("相邻分段与路径采用影响.csv",impact())
            # Explicit reproducibility: the new curve reuses exact endpoint representations.
            save("左母首段新曲线_v1.json",dict(E0=e0["manifest"],mid=mid["manifest"],curve="F=(1-2t)*F0+2t*F1+K*(H(t)-(1-2t)*H(0)-2t*H(1/2))",
                 t_domain=[0,.5],K_original_file=str(HIST/"BC_连续纠偏系数及端点原始格力.npz"),
                 K_key="000_L_router[0]",H_registry="H严格同源表达式.json",K_hash=S.previous.digest(HIST/"BC_连续纠偏系数及端点原始格力.npz")))
            result["K"]="两端极限通过"
    a=S.journal("求解调用.jsonl"); b=S.journal("求解返回.jsonl"); m=S.journal("区间评估.jsonl")
    assert len(a)==len(b) and all(x["n"]==y["n"] for x,y in zip(a,b))
    save("专项验收与双账.json",dict(gates=result,prior_calls=S.START,cumulative=S.START+len(a),optimization_used=len(a),
         interval_used=len(m),optimization_by_pack=dict(Counter(z["pack"] for z in a)),
         interval_by_pack=dict(Counter(z["pack"] for z in m)),phase_stop="提交三方联合审核"))
    print(result,flush=True)


if __name__=="__main__":
    with old.n.free_roll_model():
        main()
