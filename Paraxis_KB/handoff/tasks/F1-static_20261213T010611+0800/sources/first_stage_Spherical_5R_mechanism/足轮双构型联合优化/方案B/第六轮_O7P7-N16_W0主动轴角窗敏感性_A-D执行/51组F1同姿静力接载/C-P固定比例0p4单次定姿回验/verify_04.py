"""Generate the single authorized s=0.4 vector, then verify at original tolerances."""
from csv import writer
from hashlib import sha256
import json
from math import fsum
import os
from pathlib import Path
import sys
from time import perf_counter_ns as tick
from uuid import uuid4

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
DIAG=ARCH/"C-P零LP载荷转移比例诊断"
CZ=ARCH/"C-Z固定三列同键算术补正"
CP=ARCH/"C-P双足法向化简单次替代实案"
P_FILE=CP/"替代C-P_补正向量与误差.json"
Z_FILE=CZ/"C-Z固定三列_补正向量与误差分项.json"
M=ARCH/"C-P原预留槽正载查询"/"C-P_原矩阵与格序.npz"
CONTACT=ARCH/"C-Z法向化简补正验收"/"static_lp_candidate.py"
REVIEW=ROOT/"分析Agent1_C-P零LP载荷转移比例诊断_独立审核意见_v1.0.md"
AUTH=HERE/"JP本轮授权摘录.md"
TAPE=HERE/"C-P定姿回验持久流水.jsonl"
KEY="A/F1/+16mm/W0/51"
S=.4
LIMIT=1.e-7
EXPECTED={
    DIAG/"交付指纹.json":"9A5745E1CA6F4CA5ACFF17445B2DF5485265701B442DC748FC7DB82F3AD7C9A5",
    DIAG/"载荷转移比例与误差机读.json":"16801922E0DB6D2997C623E536808EE87B9FEA8E7F8FD4135646277EFC862675",
    DIAG/"diagnose_ratio.py":"5E5F598824FFA0E3A0B6752FEBF4031D7D6CEA89DB5B60E6D5DB49A0C77248BD",
    REVIEW:"0234118ED0EC5DFAE7F69F008ADB339C862EF934F79893F263205230FF64CD96",
    Z_FILE:"056B74BACFB9FFD4B284C54D7104A72ED79078E646BE514213907C004C17AF03",
    P_FILE:"119033E73F4B01544956C4B28CCFDD850961B2317266D0C253945FF22FCDB81C",
    M:"6992D66F6C98CAB91630B81E3AC8073C63B1B10A83264BA8F56F883D9CDAE915",
    CONTACT:"BA36A69BB0B6E3DC0078E75321DDD45407207518394CE93B200FC8D365FD005E"}


def fp(p):
    b=Path(p).read_bytes()
    return dict(bytes=len(b),sha256=sha256(b).hexdigest().upper())


def obj(p):
    return json.loads(Path(p).read_bytes())


def rows():
    return list(map(json.loads,TAPE.read_bytes().splitlines())) if TAPE.exists() else []


def event(kind,**fields):
    r=dict(event=kind,physical_key=KEY,ratio=S,monotonic_ns=tick(),**fields)
    with TAPE.open("a",encoding="utf-8",newline="\n") as f:
        f.write(json.dumps(r,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert rows()[-1]==r


def save(name,data):
    p=HERE/name
    stage=p.with_suffix(p.suffix+".writing")
    if p.exists():
        raise FileExistsError(p)
    text=json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist())+"\n"
    with stage.open("x",encoding="utf-8",newline="\n") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    stage.replace(p)
    return fp(p)["sha256"]


def locked_sources():
    marks={str(p):fp(p) for p in EXPECTED}
    for p,h in EXPECTED.items():
        assert marks[str(p)]["sha256"]==h,p
    for name,value in obj(DIAG/"交付指纹.json").items():
        path=DIAG/name
        assert fp(path)==value,path
        marks[str(path)]=value
    D=obj(DIAG/"载荷转移比例与误差机读.json")
    for path,value in D["source_fingerprints"].items():
        assert fp(path)==value,path
        marks[path]=value
    marks[str(AUTH)]=fp(AUTH)
    return marks,D


def bind():
    sources,d=locked_sources()
    assert d["physical_key"]==KEY and d["math_total"]==12529 and d["LP"]==0 and d["construction_of_new_F1_grid_vectors"]==0
    assert d["comparison_example_ratio"]==S and d["original_work_tolerance"]==LIMIT
    assert d["certified_squarely_interior_diagnostic_window"][0]<=S<=d["certified_squarely_interior_diagnostic_window"][1]
    import numpy as np
    sys.path.insert(0,str(DIAG))
    import diagnose_ratio as prior
    assert Path(prior.__file__).resolve()==DIAG/"diagnose_ratio.py"
    model,lp,lo,hi,_,weight,feet,helpers=prior.load_c()
    assert model["physical_key"]==KEY
    sys.path.insert(0,str(CONTACT.parent))
    import static_lp_candidate as cert
    assert Path(cert.__file__).resolve()==CONTACT
    cz=obj(Z_FILE)
    cp=obj(P_FILE)
    vz=obj(CZ/"C-Z固定三列_完整格力与承力验收.json")
    vp=obj(CP/"替代C-P_完整正载验收.json")
    assert vz["passed"] and not vp["passed"] and vz["physical_key"]==vp["physical_key"]==KEY
    assert obj(CP/"替代C-P_调用账.json")["cumulative"]==12529
    x0,x1=(np.asarray(v) for v in (cz["full_corrected_4321"],cp["full_4321"]))
    e0,e1=(np.asarray(v) for v in (cz["component_error_bound_4321"],cp["component_guard"]))
    for x,e,arch in ((x0,e0,vz),(x1,e1,vp)):
        assert x.shape==e.shape==(4321,) and np.all(np.isfinite(x)) and np.all(e>=0.)
        assert np.array_equal(x[:-1],np.asarray(arch["foot_grid_force_N"]).ravel())
        assert np.array_equal(e[:-1],np.asarray(arch["component_guard_N"]).ravel())
        assert np.all(np.asarray(arch["wheel_forces_N"])==0.)
        x.flags.writeable=e.flags.writeable=False
    assert np.all(x0[2160:4320]==0.) and np.all(e0[2160:4320]==0.) and np.all(e1[2160:4320]==0.)
    assert lp["Aeq"].shape==(6,4321) and lp["Aub"].shape==(11553,4321)
    card=dict(physical_key=KEY,ratio=S,fingerprints=sources,original_C_binding=model,
        scripts={name:fp(HERE/name) for name in ("verify_04.py","close_review.py")},LP=0,arithmetic_correction=0)
    return card,d,lp,lo,hi,cert,weight,feet,helpers,x0,x1,e0,e1,prior


def preflight():
    assert not rows()
    data,*_=bind()
    digest=save("C-P定姿回验_入口核验.json",data)
    event("preflight",evidence=digest,generation_count=0,LP=0,arithmetic_correction=0)
    print("Locked original C matrix, two reviewed endpoints and ratio 0.4")


def run():
    import numpy as np
    prior_rows=rows()
    assert len(prior_rows)==1 and prior_rows[0]["event"]=="preflight"
    memo=HERE/"C-P定姿回验_入口核验.json"
    assert prior_rows[0]["evidence"]==fp(memo)["sha256"]
    card,d,lp,lo,hi,cert,weight,feet,helpers,x0,x1,e0,e1,prior=bind()
    assert obj(memo)==card
    runid=uuid4().hex
    # Reserve before combining endpoints. Exclusive artifact persists across failures.
    save("单次格力生成预占.json",dict(id=runid,ratio=S,inputs=[fp(Z_FILE),fp(P_FILE)],generation_limit=1,LP=0,arithmetic_correction=0))
    event("generation_reserve",id=runid,generation_limit=1,LP=0,arithmetic_correction=0)
    try:
        x=(1-S)*x0+S*x1
        eps=np.finfo(float).eps
        rounding=(1-S)*(8*eps*abs(x0))+S*(8*eps*abs(x1))
        source=(1-S)*e0+S*e1
        band=np.nextafter(rounding+source,np.inf)
        band[(rounding==0.)&(source==0.)]=0.
        fixed=(lo==0.)&(hi==0.)
        assert np.all(x[fixed]==0.) and np.all(band[fixed]==0.)
        assert np.all(x[:-1].reshape(1440,3)[:,:2]==0.)
        x.flags.writeable=band.flags.writeable=False
        stamp=save("C-P定姿回验_唯一格力与误差.json",dict(id=runid,physical_key=KEY,ratio=S,full_4321=x,
             endpoint_C_Z_sha256=fp(Z_FILE)["sha256"],endpoint_C_P_sha256=fp(P_FILE)["sha256"],
             original_matrix_sha256=fp(M)["sha256"],archived_error_component=source,
             blend_rounding_component=rounding,full_error_4321=band,generation_count=1,LP=0,arithmetic_correction=0))
        event("generation_return",id=runid,evidence=stamp,generation_count=1)
        verify(runid,stamp,d,lp,lo,hi,cert,weight,feet,helpers,x,band,prior)
    except BaseException as err:
        event("stop",id=runid,reason=f"{type(err).__name__}: {err}")
        raise


def verify(runid,stamp,d,lp,lo,hi,cert,weight,feet,helpers,x,band,prior):
    import numpy as np
    def pass_through(p,v):
        # Read-only adapter to the original contact checks. No correction or reblend.
        assert p is lp and np.array_equal(v.view(np.uint64),x.view(np.uint64))
        return x[:-1],band[:-1],dict(one_correction=False,arithmetic_correction=0,archived_one_shot_blend=True)
    contact=cert.certify_contacts(lp,x,weight,correction_fn=pass_through)
    assert np.array_equal(contact["foot_grid_force_N"].ravel().view(np.uint64),x[:-1].view(np.uint64))
    result=cert.certify_ports(lp,contact,weight,feet,helpers)
    A=lp["Aub"]
    rhs=lp["bub"]
    eps=np.finfo(float).eps
    nominal=prior.fsdot(A,x)-rhs
    g=prior.fsdot(abs(A),band)+64*eps*(prior.fsdot(abs(A),abs(x)+band)+abs(rhs))
    protected=nominal+g
    fixed=(lo==0.)&(hi==0.)
    edge=band+32*eps*(abs(x)+band)
    edge[fixed]=0.
    low=x-lo-edge
    high=hi-x-edge
    max_rows=float(max(0.,max(protected)))
    max_bounds=float(max(0.,max(-low),max(-high)))
    if max(max_rows,max_bounds)>LIMIT:
        result["issues"].append("original work rows or variable boundaries")
    # The archived envelope also carries the source pose/first-moment errors.
    # Propagate the saved full band at the actual point, with no new force vector.
    F=lp["Aeq"]
    fb=lp["b"]
    raw=prior.fsdot(F,x)-fb
    support=np.r_[[4e-13]*3,[9.81*cert.MASS_FIRST_ROUND_KGM]*3]
    support[3:]+=2*cert.POINT_ROUND_M*(fsum(abs(x[:-1]))+fsum(band[:-1]))
    original_guard=prior.fsdot(abs(F),band)+64*eps*(prior.fsdot(abs(F),abs(x)+band)+abs(fb))+support
    balance_limit=np.r_[[1.e-5]*3,[1.e-6]*3]
    if np.any(abs(raw)+original_guard>balance_limit):
        result["issues"].append("original C six-dimensional robust equilibrium")
    world_nominal=result["body_floating_force_moment"]
    p=lp["m"]["points"]
    W=np.vstack((np.broadcast_to(np.eye(3)[:,None,:],(3,1440,3)),
        np.cross(p[:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1))).reshape(6,4320)
    load=np.asarray(weight["weight_world_origin"])
    wguard=prior.fsdot(abs(W),band[:-1])+64*eps*(prior.fsdot(abs(W),abs(x[:-1])+band[:-1])+abs(load))+support
    world_check=prior.fsdot(W,x[:-1])+load
    if np.any(np.maximum(abs(world_nominal),abs(world_check))+wguard>balance_limit):
        result["issues"].append("world-origin six-dimensional robust equilibrium")
    ports=actual_port_bounds(result,d)
    if not all(group["within"] for foot in ports for group in foot["groups"].values()):
        result["issues"].append("propagated interface residual envelope")
    right=result["normal"][1]
    interval=[float(np.nextafter(right["lower_N"],-np.inf)),float(np.nextafter(right["upper_N"],np.inf))]
    if not 0.<interval[0]<=interval[1]<=1.:
        result["issues"].append("original bounded right-foot positive query")
    monitored={}
    for col in (14,77):
        monitored[str(col)]=dict(column_0=col,left_cell_0=col//3,actual_normal_N=x[col],working_upper_N=hi[col],
             inherited_and_blend_error_N=band[col],total_work_guard_N=edge[col],
             signed_conservative_upper_excess_N=-high[col],
             remaining_to_original_tolerance_N=LIMIT+high[col])
    assert np.all(np.asarray(result["wheel_forces_N"])==0.)
    assert np.all(x[fixed]==0.) and np.all(band[fixed]==0.)
    report_csv(protected,nominal,g,lo,hi,x,band,edge,low,high,fixed)
    contact_csv(lp,cert,x,band)
    passed=not result["issues"]
    result.update(passed=passed,physical_key=KEY,id=runid,ratio=S,
         vector_sha256=stamp,original_work_matrix_sha256=fp(M)["sha256"],
         original_C_equilibrium_residual=raw,original_C_equilibrium_guard=original_guard,
         world_equilibrium_compensated=world_check,world_equilibrium_guard=wguard,
         original_balance_tolerances=balance_limit,work_inequality_count=len(protected),variable_count=len(x),
         work_constraint_tol=LIMIT,max_inequality_excess=max_rows,max_variable_bound_excess=max_bounds,
         strict_zero_variables=int(sum(fixed)),worst_work_row_0=int(np.argmax(protected)),
         worst_upper_column_0=int(np.argmin(high)),worst_lower_column_0=int(np.argmin(low)),
         monitored_left_work_upper=monitored,port_residual_error_envelopes=ports,
         right_normal_conservative_interval_N=interval,right_positive_main_witness=passed,
         at_least_one_N=passed and interval[0]>=1.,LP=0,arithmetic_correction=0)
    # Forces and bands have one canonical stored vector. Group results reference that file.
    result.pop("foot_grid_force_N")
    result.pop("component_guard_N")
    digest=save("C-P定姿回验_完整约束及接口.json",result)
    event("verdict",id=runid,evidence=digest,passed=passed)
    print("C-P s=.4",passed,interval,"column tolerance margins",
          [q["remaining_to_original_tolerance_N"] for q in monitored.values()],result["issues"])
    if not passed:
        raise ValueError("original same-pose strict conditions rejected")


def actual_port_bounds(result,d):
    import numpy as np
    base=d["port_affine_checks"]
    actual=result["N16_part_force_check"]
    out=[]
    for i,raw in enumerate(actual["ports_and_ends"]):
        r={"rod_force":raw["rod_force_res_N"],"rod_moment":raw["rod_moment_res_Nm"],
           "assembly_force":raw["E_map_res"][:3],"assembly_moment":raw["E_map_res"][3:],
           "passive_Roll":raw["passive_Roll_Nm"],"passive_Pitch":raw["passive_Pitch_Nm"],
           "N16_mapped_axis_agreement":np.asarray(raw["tau"])-np.asarray(result["twelve_axis_effort_Nm"][8+2*i:10+2*i])}
        for j,port in enumerate(raw["support"]):
            r[f"support_{j}_force"]=port["force_res"]
            r[f"support_{j}_moment"]=port["moment_res"]
        groups={}
        for name,v in r.items():
            prec=base[i]["conservative_residual_group_bounds"][name]
            z,p=prec["bounds_at_archive_endpoints"]
            affine=float(np.nextafter((1-S)*z+S*p,np.inf))
            nominal=float(np.max(abs(np.asarray(v))))
            bound=float(np.nextafter(affine+nominal,np.inf))
            groups[name]=dict(nominal_abs_max=nominal,endpoint_inherited_component_bound=affine,
                conservative_abs_upper=bound,tolerance=prec["original_tolerance"],within=bound<=prec["original_tolerance"])
        out.append(dict(side=("L","R")[i],groups=groups))
    return out


def contact_csv(lp,cert,x,band):
    import numpy as np
    m=lp["m"]
    f=x[:-1].reshape(1440,3)
    e=band[:-1].reshape(1440,3)
    z=f[:,2]
    eps=32*np.finfo(float).eps
    cap=lp["pressure"]
    pressure=np.divide(z,1000*m["area"],out=np.zeros(len(z)),where=m["area"]>0.)
    pressure_margin=cap-z-e[:,2]-eps*(abs(z)+cap)
    pressure_margin[~lp["active"]]=0.
    force_margin=z-e[:,2]-eps*abs(z)
    contact=f[:,:2]@cert.DIR.T-cert.BETA*z[:,None]
    guard=e[:,:2]@abs(cert.DIR.T)+cert.BETA*e[:,2,None]+eps*(
          abs(f[:,:2])@abs(cert.DIR.T)+cert.BETA*abs(z)[:,None])
    with (HERE/"1440格接触误差回验.csv").open("x",encoding="utf-8-sig",newline="") as out:
        csv=writer(out)
        csv.writerow(("grid_0","side_0L_1R","area_m2","pressure_kPa","normal_lower_N",
                      "pressure_force_margin_N",*[f"friction_plane_{k}_slack_N" for k in range(8)]))
        csv.writerows((i,int(side),a,p,fn,sl,*planes) for i,(side,a,p,fn,sl,planes) in enumerate(
            zip(m["sides"],m["area"],pressure,force_margin,pressure_margin,-contact-guard)))


def report_csv(protected,nominal,g,lo,hi,x,e,guard,low,high,fixed):
    with (HERE/"11553条工作不等式回验.csv").open("x",encoding="utf-8-sig",newline="") as f:
        w=writer(f)
        w.writerow(("row_0","nominal_LHS_minus_RHS","error_allowance","protected_excess","remaining_to_tolerance"))
        w.writerows(zip(range(len(protected)),nominal,g,protected,LIMIT-protected))
    with (HERE/"4321个工作变量边界回验.csv").open("x",encoding="utf-8-sig",newline="") as f:
        w=writer(f)
        w.writerow(("column_0","lower","upper","force_or_margin","component_error","work_guard","protected_lower_slack",
                    "protected_upper_slack","strict_zero","lower_remaining_to_tolerance","upper_remaining_to_tolerance"))
        w.writerows(zip(range(len(x)),lo,hi,x,e,guard,low,high,fixed,LIMIT+low,LIMIT+high))


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="preflight":
        preflight()
    elif mode=="execute":
        run()
    else:
        raise PermissionError("fixed s=0.4 same-pose zero-LP run only")