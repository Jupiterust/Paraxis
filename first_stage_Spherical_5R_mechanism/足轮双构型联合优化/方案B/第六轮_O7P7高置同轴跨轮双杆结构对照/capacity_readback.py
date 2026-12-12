"""Use the retained witnesses for trade-offs and counted housing-axis proxies."""
from study import *
import numpy as np

def axis_space(g,f,r,peer):
    a=g["wheel_axis_local"]
    center=g["o"].mean(axis=0)
    ds=[]
    bs=list(g["obstacles"])
    if f.get("neighbor") is not None:
        nr,ne=f["neighbor"];R=f["R"];E=f["Ep"]
        bs+= [(f"邻腿 {tag}",R.T@(nr@x+ne-E),R.T@nr@n,l,h,d,inn)
                 for tag,x,n,l,h,d,inn in peer["obstacles"] if tag.startswith("CPE")]
    pitch,roll,_=coordinates(f["q"],g["side"])
    z=np.array([0.,0.,.014])
    for index,pos in enumerate(g["o"]):
        outward=np.sign((pos-center)@a)*a
        for label,direction,limit in (("内侧", -outward, min(.060,np.linalg.norm(pos-center))),("外侧",outward,.060)):
            xs=np.linspace(0.,limit,121)
            xx=pos+xs[:,None]*direction
            obstacles={}
            for tag,loc,axis,lo,hi,R,inn in bs:
                obstacles[tag]=cylinder_sdf(xx,loc,axis,lo,hi,R,inn)
            for k,ssd in enumerate(g["stock"]["carrier"]):
                _,_,*v=ssd
                ctr=np.array([v[0],v[1],v[2]+v[-1]/2])*.001
                obstacles[f"I研究盒{k+1}"]=box_sdf(xx@pitch,ctr,np.array(v[-3:])*.0005)
            pp=(xx@pitch-z)@roll+z
            obstacles["A板"]=extrude_sdf(pp,g["board_poly_m"],-.05,-.042)
            if f.get("R") is not None:
                obstacles["地面"]=(xx@f["R"].T+f["Ep"])[:,2]
            # Body radial size at a profile plane: spheres bound radial disks.
            y=np.min(np.stack(list(obstacles.values())),axis=0)
            half=xs[1]/2.
            for mm in (0,10,20,30,40,50,60):
                if mm*1e-3>limit+1e-12:continue
                jj=np.where(xs<=mm*.001+1e-12)[0]
                lo=np.min(y[jj])-half
                weak=min(obstacles,key=lambda k:min(obstacles[k][jj]))
                if len(jj)<len(xs) and abs(xs[jj[-1]]-mm*.001)>1e-12:
                    lo=min(lo,float(y[jj[-1]]-(mm*.001-xs[jj[-1]])))
                ds.append(dict(channel=index+1,end=label,axial_test_mm=mm,checked_limit_mm=limit*1000,
                    conservative_clearance_radius_mm=lo*1000,
                    conditional_cylinder_diameter_mm=2*max(lo,0.)*1000,limiting_pair=weak,
                    scope="以轴线圆柱为代理，档位从数学曲柄轴原点起，未计接头、壳体连接、同轴对置壳、运行件扫掠及工具"))
            fail=np.flatnonzero(y<-1e-8)
            ds.append(dict(channel=index+1,end=label,axial_test_mm=None,checked_limit_mm=limit*1000,
                first_negative_axis_sample_mm=xs[fail[0]]*1000 if len(fail) else None,
                scope="有限占位代理，内侧两壳必须共同满足轴向占位之和≤中心距"))
    return dict(profiles=ds)

def row_array(row,k):
    return np.array(json.loads(row[k]))
def summarize():
    book=j(O/"C_三本预算总账与停点.json")
    assert not (O/"C_组合及候选决策.json").exists()
    old_pin=j(O/"A_签批与初始输入指纹.json")
    assert all(sha(Path(k))==v for k,v in old_pin.items())
    # Restore original correspondence without touching geometry records or
    # prior fingerprints. World transforms are exact archive reads.
    raw_geom=j(O/"A_全精度种子和坐标字典.json")
    arch=j(old.JSON_SRC)
    pword=j(PR/"BC_完整回放执行指纹.json")
    old.neutral_hand={k:{s:np.array(v) for s,v in d.items()} for k,d in (("rest",pword["rest_rotation"]),("e0_q",pword["e0_q_rad"]))}
    body={}
    for rr in csvs(old.FOOT_SRC):
        ww=old.frame(rr,arch)
        body[ww["group"],ww["index"],ww["side"]]=ww
    for (d,i,s),f in body.items():
        peer=body[d,i,"R" if s=="L" else "L"]
        f["neighbor"]=peer["R"],peer["Ep"]
    stocks=j(old.STOCK_SRC)["stock_mm"]
    geos={}
    for k,spec in raw_geom.items():
        n,s=k.split("/")
        g=vectorize(spec)
        g["side"]=s;g["stock"]=stocks
        g["neutral_joints"]={z:np.array(q) for z,q in g["neutral_joints"].items()}
        g["obstacles"]=stock_cylinders(g)
        geos["G08" if n=="A" else n,s]=g
    for kind,n in FN.items():
        path=O/(n+"调用.jsonl")
        if path.exists():
            for ln in path.read_text(encoding="utf8").splitlines():
                log=json.loads(ln)
                COUNTS[log["gate"],kind]+=1
    complete=csvs(O/"B_456条同口径完整对比.csv")
    stage1=csvs(O/"A_关口一高置共轴与E0走杆.csv")
    priority=csvs(O/"B_16工况逐种子闸门.csv")
    known={}
    speeds=[]; mounts=[]; tilt=[]; nodes=[]
    settings=["G08","B04","B05"]
    for g in settings:
        rr=[r for r in complete if r["seed"]==g]
        for d in "LR":
            for s in "LR":
                parts=sorted([r for r in rr if r["direction"]==d and r["side"]==s and r["node"]],key=lambda x:int(x["node"]))
                t=np.unwrap([row_array(r,"theta_rad") for r in parts],axis=0)
                assert len(parts)==65
                for i,(a,b) in enumerate(zip(parts,parts[1:])):
                    s0=body[d,i,s]["s"];s1=body[d,i+1,s]["s"]
                    dq=(t[i+1]-t[i])/(s1-s0)
                    speeds.append(dict(seed=g,direction=d,side=s,from_frame=a["frame"],to_frame=b["frame"],
                             source_from=a["local_eval"],source_to=b["local_eval"],ds=s1-s0,
                             unwrapped_theta_start_rad=t[i],unwrapped_theta_end_rad=t[i+1],
                             crank_rad_per_path_s=dq,torque_start_Nm=row_array(a,"tau_Nm"),torque_end_Nm=row_array(b,"tau_Nm"),
                             scope="实际转速再乘ds/dt"))
        for a in rr:
            location=arrscope(a)
            for e,t in json.loads(a["fixed_pin_tilt_deg"]).items():
                for i,v in enumerate(t,1):
                    tilt.append(dict(**location,host=e,rod=i,tilt_deg=v))
            # Compare object-agnostic equal rod radius; use minimum across
            # every modeled segment too, so rod/other-crank with r_crank=0
            # cannot escape the bound in the stage table.
            ours=json.loads(a["min_all_proxy"])
            rlim=min(float(a["nominal_rod_radius_ceiling_with_other_crank_zero_mm"]),ours["lower_bound_mm"])
            nodes.append(dict(**location,threeD_wheel_lower_mm=json.loads(a["min_rod_mainwheel"])["lower_bound_mm"],
                wheel_axial_split_mm=a["min_side_gap_mm"],nominal_same_rod_radius_mm=rlim,global_limit=ours["pair"],
                nominal_diameter_for_allowance_1mm_with_zero_crank_radius_mm=2*max(0.,rlim-1.)))
        sbase=next(a for a in rr if a["direction"]=="L" and a["side"]=="L" and a["node"]=="0")
        check=[r for r in rr if r["direction"]=="L" and r["node"] in ("0","64")]
        check+= [r for r in (stage1 if g=="G08" else priority) if r["seed"]==g and r["frame"].endswith("wheel/0")]
        for r in check:
            g0=geos[g,r["side"]]; other=geos[g,"L" if r["side"]=="R" else "R"]
            if r["node"]:
                ff=body[r["direction"],int(r["node"]),r["side"]]
            else:
                w=arch["wheel"][0]["actual"]
                def transform(side):
                    t=w[side]
                    return (np.asarray(t["CPE"]["R_world_from_local"])@old.neutral_hand["rest"][side].T,
                            np.array(t["joints_world_m"]["E"]))
                R,E=transform(r["side"])
                ff=dict(R=R,Ep=E,q=row_array(r,"q_rad"),neighbor=transform(other["side"]))
            inp=dict(frame=r["frame"],version=r["version"],side=r["side"],source_call=r["local_eval"])
            ii,z=call(3,"explicit_A" if g=="G08" else "explicit_B",g0,inp,dict(role="驱动轴同帧有限占位截面"),axis_space,g0,ff,r,other)
            mounts+= [dict(**arrscope(r),eval_new=ii,**w) for w in z["profiles"]]
    for table_name,data in (("C_逐段曲柄速率与载荷.csv",speeds),("C_逐态压杆可用半径保守下界.csv",nodes),
                            ("C_两驱动轴内外占位有限截面.csv",mounts),("C_球铰固定销偏摆.csv",tilt)):
        table(table_name,data)
    primary=[r for r in priority+stage1 if r["side"]=="L" and r["direction"]=="L" and r["node"] in ("0","64")]
    pairs=[]
    for name in ("B01","B02","B03","B04","B05","B06","B07","B08","B09","B10","B11","B12"):
        ref="G08" if name in ("B01","B02","B03") else "B02"
        for k in ("0","64"):
            f=next(r for r in primary if r["seed"]==name and r["node"]==k)
            z=next(r for r in primary if r["seed"]==ref and r["node"]==k)
            v=dict(seed=name,reference=ref,node=int(k),f_call=f["local_eval"],ref_call=z["local_eval"],f_stop=f["stop"])
            if f["min_rod_mainwheel"]:
                v.update(wheel_B_minus_ref_mm=json.loads(f["min_rod_mainwheel"])["lower_bound_mm"]-json.loads(z["min_rod_mainwheel"])["lower_bound_mm"],
                         side_B_minus_ref_mm=float(f["min_side_gap_mm"])-float(z["min_side_gap_mm"]),
                         crank_demand_delta_Nm=row_array(f,"tau_Nm")-row_array(z,"tau_Nm"),
                         rod_demand_delta_N=row_array(f,"f_N")-row_array(z,"f_N"),
                         EI_delta_Nm2=row_array(f,"EI_req_SF1_Ke1_Lu_eye_Nm2")-row_array(z,"EI_req_SF1_Ke1_Lu_eye_Nm2"))
            pairs.append(v)
    table("C_只改站位或单变量_E0和064配对.csv",pairs)
    summaries={}
    for name in settings:
        pick=lambda data:[r for r in data if r["seed"]==name]
        out=min(pick(nodes),key=lambda r:r["nominal_same_rod_radius_mm"])
        pb=max(pick(tilt),key=lambda r:abs(r["tilt_deg"]))
        vs=max(pick(speeds),key=lambda r:max(abs(r["crank_rad_per_path_s"])))
        x=[r for r in pick(mounts) if r["axial_test_mm"]==20 and r["end"]=="外侧"]
        ax=min(x,key=lambda r:r["conditional_cylinder_diameter_mm"])
        summaries[name]=dict(rod_radius_low=out,maximum_misalignment=pb,max_speed=vs,min_axis_proxy_at_20mm=ax)
    current={k:{stage:COUNTS[stage,k] for stage in (1,2,3)} for k in LIMIT}
    assert all(v<=LIMIT[k][s] for k,m in current.items() for s,v in m.items())
    book.update(counts=current,new_support_geometry="18个既有姿态的C包驱动轴占位截面；此前4个未保存调用和1个失败调用均已记账")
    save("C_三本预算总账与停点.json",book)
    save("C_组合及候选决策.json",dict(decision="保留G08 A；B05为有条件的结构挑战者，不推荐晋级工装验证",
        prioritized_B_next_evidence="在同一374～376 mm长杆和输出布置下证明两端销轴可达、真实EI及完整驱动/两站/装拆包络",
        summaries=summaries,compare_indices=pairs,additional_script=sha(Path(__file__))))
def arrscope(a):
    return {k:a[k] for k in ("seed","side","frame","direction","node","version","source_call","local_eval")}
if __name__=="__main__":summarize()

