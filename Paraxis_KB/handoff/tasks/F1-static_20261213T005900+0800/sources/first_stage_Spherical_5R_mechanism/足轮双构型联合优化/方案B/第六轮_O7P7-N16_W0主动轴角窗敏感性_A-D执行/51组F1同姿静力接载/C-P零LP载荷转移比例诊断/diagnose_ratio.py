"""Analyze affine endpoint envelopes only. Never construct a force vector at a new ratio."""
from csv import writer
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
import json
from math import fsum
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix,issparse
from port_affine import derivative

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
ROOT=ARCH.parent
Z=ARCH/"C-Z固定三列同键算术补正"
P=ARCH/"C-P双足法向化简单次替代实案"
ORIG=ARCH/"C-P原预留槽正载查询"
M=ORIG/"C-P_原矩阵与格序.npz"
KEY="A/F1/+16mm/W0/51"
EPS=np.finfo(float).eps
TOL=1.e-7
SEARCH_TEST=.4
REVIEW=ROOT/"分析Agent1_C-P双足法向化简替代槽停点_独立审核意见_v1.0.md"

def fp(path):
    b=path.read_bytes()
    return dict(bytes=len(b),sha256=sha256(b).hexdigest().upper())

def obj(path):
    return json.loads(path.read_bytes())

def write(name,data):
    with (HERE/name).open("x",encoding="utf-8",newline="\n") as f:
        json.dump(data,f,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.tolist())
        f.write("\n")

def pin():
    expected={
        Z/"交付指纹.json":"7215EC686DF5678761608A647CF7D4235F833497CFE70972D779635E06C74739",
        P/"交付指纹.json":"165584767DDE348047AC3A6442AEC3A3DA42762B2F864676CF9F4380A5C0E196",
        ORIG/"交付指纹.json":"527D7FE3F5459F9EC30DA40970C8A637C0C14F366374B386F08C956F5EF7B486",
        M:"6992D66F6C98CAB91630B81E3AC8073C63B1B10A83264BA8F56F883D9CDAE915",
        REVIEW:"EDA7FEDE25C7EEB984AD7AD47569191A2F067E3361E75047B7F791F9B6CAC341"}
    assets={str(p):fp(p) for p in expected}
    assert all(assets[str(p)]["sha256"]==h for p,h in expected.items())
    for folder in (Z,P,ORIG):
        for name,mark in obj(folder/"交付指纹.json").items():
            path=folder/name
            assert fp(path)==mark,path
            assets[str(path)]=mark
    assets[str(HERE/"JP本轮授权摘录.md")]=fp(HERE/"JP本轮授权摘录.md")
    return assets

def load_c():
    spec=spec_from_file_location("cp_readonly",ORIG/"worker.py")
    old=module_from_spec(spec)
    spec.loader.exec_module(old)
    card,lp,lo,hi,_,cert,weight,feet,helpers=old.bind()
    assert card["physical_key"]==KEY
    with np.load(M,allow_pickle=False) as m:
        A=csr_matrix((m["ub_values"],m["ub_columns"],m["ub_rows"]),shape=tuple(m["ub_shape"]))
        assert (lp["Aub"]-A).nnz==0 and np.array_equal(lp["bub"],m["u"])
        assert np.array_equal(lp["Aeq"],m["eq"]) and np.array_equal(lp["b"],m["b"])
        assert np.array_equal(lo,m["lower"]) and np.array_equal(hi,m["upper"])
        for n,j in (("local","local"),("points","world"),("sides","side"),("area","area")):
            assert np.array_equal(lp["m"][n],m[j])
    return card,lp,lo,hi,cert,weight,feet,helpers

def cap_ratio(z,p):
    # Inputs are lower slack at the two endpoints relative to the original tolerance.
    assert np.all(z>=0.)
    limiting=np.isfinite(z)&(p<0.)
    ratio=np.ones_like(z)
    ratio[limiting]=z[limiting]/(z[limiting]-p[limiting])
    return ratio

def fsdot(A,x):
    if issparse(A):
        M=A.tocsr()
        return np.asarray([fsum(float(v)*float(x[k]) for v,k in zip(
            M.data[M.indptr[j]:M.indptr[j+1]],M.indices[M.indptr[j]:M.indptr[j+1]])) for j in range(M.shape[0])])
    return np.asarray([fsum(float(a)*float(v) for a,v in zip(row,x) if a and v) for row in A])


def envelope(lp,x,e,lo,hi,cert,weight):
    # These are endpoint coefficients of enclosing affine functions, not
    # candidate forces. For 0<=s<=1 the 8-eps allowance encloses blend rounding
    # (rounded subtraction, two products and addition) without cancellation.
    rounding=8*EPS*abs(x)
    band=np.nextafter(e+rounding,np.inf)
    band[(e==0.)&(x==0.)]=0.
    xabs=abs(x)
    g=band+32*EPS*(xabs+band)
    exact=(lo==0.)&(hi==0.)
    g[exact]=0.
    A=lp["Aub"]
    b=lp["bub"]
    dot=fsdot(A,x)-b
    grow=fsdot(abs(A),band)+64*EPS*(fsdot(abs(A),xabs+band)+abs(b))
    work_lo=x-lo-g
    work_hi=hi-x-g
    data=dict(work_lower=work_lo,work_upper=work_hi,work_rows=-dot-grow)
    model=lp["m"]
    f=x[:-1].reshape(1440,3)
    be=band[:-1].reshape(1440,3)
    assert np.all(f[:,:2]==0.) and np.all(be[:,:2]==0.)
    picked=f[:,2]
    ez=be[:,2]
    eps=32*EPS
    physical_cap=lp["pressure"]
    data["nonnegative"]=picked-ez-eps*(abs(picked)+ez)
    data["pressure"]=physical_cap-picked-ez-eps*(abs(picked)+ez+physical_cap)
    data["friction_octagon"]=cert.BETA*(picked-ez-eps*(abs(picked)+ez))
    data["pressure"][physical_cap==0.]=0.
    scoped={}
    normals=[]
    for i in range(2):
        idx=model["sides"]==i
        xy=model["local"][idx,:2]
        K=np.c_[xy[:,0]-.025,-.145-xy[:,0],xy[:,1]-.045,-.045-xy[:,1]]
        C=picked[idx]
        E=ez[idx]
        span=fsum(E)
        F=fsum(C)
        err=span+eps*(fsum(abs(C))+span)
        normals.append((F-err,F+err))
        scoped[f"{i}_cop"]=-fsdot(K.T,C)-fsdot(abs(K).T,E)-cert.POINT_ROUND_M*(fsum(abs(C))+span)-eps*fsdot(abs(K).T,abs(C)+E)
    T=model["motor_map"]
    force=x[:-1]
    fe=band[:-1]
    t=-(fsdot(T,force)+model["gravity"])
    terr=(fsdot(abs(T),fe)+cert.TAU_COEF_ROUND*(fsum(abs(force))+fsum(fe))+cert.TAU_OFFSET_ROUND+
          64*EPS*(fsdot(abs(T),abs(force)+fe)+abs(model["gravity"])))
    scoped["axis_capacity"]=model["caps"]-abs(t)-terr
    eq=lp["Aeq"]
    rhs=lp["b"]
    orig=abs(fsdot(eq,x)-rhs)+fsdot(abs(eq),band)+64*EPS*(fsdot(abs(eq),xabs+band)+abs(rhs))
    source=np.r_[[4e-13]*3,[9.81*cert.MASS_FIRST_ROUND_KGM]*3]
    source[3:]+=2*cert.POINT_ROUND_M*(fsum(abs(force))+fsum(fe))
    scoped["balance_C"]=orig+source
    W=np.asarray(weight["weight_world_origin"])
    wx=model["points"]
    eqw=np.vstack((np.broadcast_to(np.eye(3)[:,None,:],(3,1440,3)),
                   np.cross(wx[:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1))).reshape(6,-1)
    world=abs(fsdot(eqw,force)+W)+fsdot(abs(eqw),fe)+64*EPS*(fsdot(abs(eqw),abs(force)+fe)+abs(W))
    scoped["balance_world"]=world+source
    assert np.all(f[physical_cap==0.]==0.) and np.all(be[physical_cap==0.]==0.)
    return data,scoped,np.asarray(normals),band,t

def mix_ends(z,p,t):
    # Blend of scalar constraint bounds only, never a grid force.
    return np.longdouble(1-t)*z+np.longdouble(t)*p

def old_port_values(record):
    pieces={name:np.asarray(record[name]) for name in ("tau","O_on_support","F_on_CPE","E_on_CPE",
        "rod_force_on_rod_U","rod_force_on_rod_V","roll_S_on_I","rod_pressure_N","yaw_on_CPE_Nm")}
    res={"rod_force":np.asarray(record["rod_force_res_N"]),"rod_moment":np.asarray(record["rod_moment_res_Nm"]),
        "assembly_force":np.asarray(record["E_map_res"][:3]),"assembly_moment":np.asarray(record["E_map_res"][3:]),
        "passive_Roll":np.asarray(record["passive_Roll_Nm"]),"passive_Pitch":np.asarray(record["passive_Pitch_Nm"])}
    for j,port in enumerate(record["support"]):
        for name in ("near","far","axial_N","output_holding_Nm"):
            pieces[f"support_{j}_{name}"]=np.asarray(port[name])
        for src,dst in (("force_res","force"),("moment_res","moment")):
            res[f"support_{j}_{dst}"]=np.asarray(port[src])
    return pieces,res

def ports(lp,feet,helpers,cert,vectors,bands,tvalues,verdicts):
    import numpy as np
    df=helpers[2]
    points=lp["m"]["points"]
    T=lp["m"]["motor_map"]
    gravity=lp["m"]["gravity"]
    full=[]
    for i in (0,1):
        foot=feet[i]
        units=np.broadcast_to(np.eye(3),(720,3,3))
        arms=points[i*720:(i+1)*720]-foot["E"]
        W=np.c_[units,np.cross(arms[:,None,:],units)].reshape(2160,6).T
        mats,rs,Tlocal,scale=derivative(foot,i,df)
        caps={}
        forces=[]
        direct=[]
        values=[]
        for k in (0,1):
            zone=slice(i*2160,(i+1)*2160)
            x=vectors[k][zone]
            band=bands[k][zone]
            w=fsdot(W,x)
            ew=fsdot(abs(W),band)+64*EPS*fsdot(abs(W),abs(x)+band)
            ew[3:]+=2*cert.POINT_ROUND_M*(fsum(abs(x))+fsum(band))
            saved=verdicts[k]["N16_part_force_check"]["ports_and_ends"][i]
            p,r=old_port_values(saved)
            # Enclose finite arithmetic in the frozen 2x2 load solve and port
            # products in addition to the transported grid and point bands.
            influence=max(1.,scale["transform_inf"],scale["max_length_m"],scale["rod_transmission_inverse_inf"])
            mag=max(1.,fsum(abs(x)),max(float(np.max(abs(v))) for v in p.values()))
            safety=16384*EPS*mag*influence*max(1.,.030/.018)
            forces.append(w)
            values.append((p,r))
            bounded={n:abs(r[n])+abs(g)@ew+safety for n,g in rs.items()}
            direct.append(bounded)
            caps[k]=dict(port_wrench=w,port_wrench_error=ew,arithmetic_envelope=safety,
                 output_error_bounds={n:abs(g)@ew+safety for n,g in mats.items()},
                 interface_residual_abs_bounds=bounded)
        wp=forces[1]-forces[0]
        const=max(float(np.max(abs(values[1][0][n]-values[0][0][n]-g@wp))) for n,g in mats.items())
        assert const<1.e-9
        # The original independent N16-versus-motor mapping compares signed torques.
        # Use the difference operator to preserve correlated grid uncertainties.
        axis=slice(8+2*i,10+2*i)
        orig_operator=T[axis]
        op=orig_operator.copy()
        op[:,2160*i:2160*(i+1)]+=Tlocal@W
        for k in (0,1):
            x=vectors[k][:-1]
            band=bands[k][:-1]
            nominal=abs(values[k][0]["tau"]-tvalues[k][axis])
            total=(nominal+fsdot(abs(op),band)+cert.TAU_COEF_ROUND*(fsum(abs(x))+fsum(band))
                   +cert.TAU_OFFSET_ROUND+caps[k]["arithmetic_envelope"]
                   +abs(Tlocal[:,3:])@np.repeat(2*cert.POINT_ROUND_M*(fsum(abs(x))+fsum(band)),3))
            caps[k]["interface_residual_abs_bounds"]["N16_mapped_axis_agreement"]=total
        bound_groups={}
        for name in caps[0]["interface_residual_abs_bounds"]:
            limits=1.e-5 if name in ("rod_force","assembly_force","support_0_force","support_1_force") else 1.e-6
            # The original combined E-map residual uses 1e-6 for all components.
            if name=="assembly_force":
                limits=1.e-6
            b0=float(np.max(caps[0]["interface_residual_abs_bounds"][name]))
            b1=float(np.max(caps[1]["interface_residual_abs_bounds"][name]))
            assert max(b0,b1)<limits,(i,name,b0,b1,limits)
            bound_groups[name]=dict(bounds_at_archive_endpoints=[b0,b1],original_tolerance=limits)
        full.append(dict(side=("L","R")[i],scale_factors=scale,endpoint_delta_map_max_error=const,
            endpoint_port_evidence=caps,residual_op_inf={n:float(np.max(abs(g))) for n,g in rs.items()},
            conservative_residual_group_bounds=bound_groups))
    return full

def main():
    sources=pin()
    card,lp,lo,hi,cert,w,feet,helpers=load_c()
    z=obj(Z/"C-Z固定三列_补正向量与误差分项.json")
    p=obj(P/"替代C-P_补正向量与误差.json")
    reports=[obj(Z/"C-Z固定三列_完整格力与承力验收.json"),obj(P/"替代C-P_完整正载验收.json")]
    assert all(r["physical_key"]==KEY for r in reports)
    assert reports[0]["passed"] and not reports[1]["passed"] and reports[1]["work_check"]["finite_eq"]
    assert obj(P/"替代C-P_调用账.json")["cumulative"]==12529
    vectors=[np.asarray(z["full_corrected_4321"]),np.asarray(p["full_4321"])]
    errors=[np.asarray(z["component_error_bound_4321"]),np.asarray(p["component_guard"])]
    for i,x in enumerate(vectors):
        x.flags.writeable=False
        assert x.shape==(4321,) and errors[i].shape==(4321,) and np.isfinite(x).all() and np.min(errors[i])==0.
        assert np.array_equal(x[:-1],np.asarray(reports[i]["foot_grid_force_N"]).ravel())
        assert np.array_equal(errors[i][:-1],np.asarray(reports[i]["component_guard_N"]).ravel())
        assert np.all(np.asarray(reports[i]["wheel_forces_N"])==0.)
    assert np.all(vectors[0][2160:4320]==0.) and np.all(errors[0][2160:4320]==0.)
    assert np.all(errors[1][2160:4320]==0.)
    results=[envelope(lp,x,e,lo,hi,cert,w) for x,e in zip(vectors,errors)]
    v0,a0,n0,b0,t0=results[0]
    v1,a1,n1,b1,t1=results[1]

    assert len(v0["work_rows"])==11553 and len(v0["work_lower"])==4321
    caps={n:cap_ratio(v0[n]+TOL,v1[n]+TOL) for n in ("work_lower","work_upper","work_rows")}
    upper_limited=np.flatnonzero(caps["work_upper"]<1.)
    assert np.array_equal(upper_limited,[14,77]) and min(caps["work_rows"])==min(caps["work_lower"])==1.
    # Positive contact bounds and original physical margins use zero slack, rather than the work-row tolerance.
    strict_margin=("nonnegative","pressure","friction_octagon")
    for n in strict_margin:
        assert min(v0[n])>=0. and min(v1[n])>=0.,n
    for name in ("0_cop","1_cop","axis_capacity"):
        assert min(a0[name])>=0. and min(a1[name])>=0.,name
    for name in ("balance_C","balance_world"):
        assert np.all(np.maximum(a0[name],a1[name])<=np.r_[[1.e-5]*3,[1.e-6]*3])
    assert n0[0,0]>0. and n1[0,0]>0.
    assert n0[1,0]==n0[1,1]==0. and 0.<n1[1,0]<=n1[1,1]<1.

    upper=float(min(caps["work_upper"]))
    safe_upper=float(np.floor(upper*1.e6)/1.e6)
    assert SEARCH_TEST<safe_upper<upper
    ports_info=ports(lp,feet,helpers,cert,vectors,[b0,b1],[t0,t1],reports)
    checks={}
    for j in (14,77):
        checks[str(j)]=dict(left_grid_0=j//3,upper_N=hi[j],
            nominal_endpoint_N=[v[j] for v in vectors],
            endpoint_archived_component_error_N=[v[j] for v in errors],
            endpoint_work_excess_bound_N=[-v["work_upper"][j] for v in (v0,v1)],
            affine_cap=float(caps["work_upper"][j]),original_numeric_tolerance=TOL,
            excess_bound_at_s_0p4_N=float(-mix_ends(v0["work_upper"][j],v1["work_upper"][j],SEARCH_TEST)))
    row_list=[]
    for typ in caps:
        for j,x in enumerate(caps[typ]):
            row_list.append((typ,j,*[a[j] for a in (v0[typ],v1[typ])],float(x)))
    with (HERE/"原工作行与边界比例系数.csv").open("x",encoding="utf-8-sig",newline="") as f:
        csv=writer(f)
        csv.writerow(("item","zero_based_id","guarded_slack_at_CZ","guarded_slack_at_rejected_CP","upper_ratio_given_tolerance"))
        csv.writerows(row_list)
    for name,v in sources.items():
        assert fp(Path(name))==v
    d=dict(physical_key=KEY,source_fingerprints=sources,physical_binding=card["evidence"],
         original_work_tolerance=TOL,preserved_original_positive_status="undecided",
         arch_endpoints_both_used=True,construction_of_new_F1_grid_vectors=0,LP=0,new_corrections=0,
         upper_ratio_from_work_edge_envelope=upper,safe_ratio_upper_rounded_down=safe_upper,
         certified_squarely_interior_diagnostic_window=[.125,.4],
         right_force_analytic_lower_per_ratio_N=n1[1,0],
         right_force_analytic_upper_per_ratio_N=n1[1,1],
         lowest_right_load_lower_bound_in_interior_window_N=float(.125*n1[1,0]),
         additional_blend_rounding_eps_factor=8,working_row_rounding_eps_factor=64,
         comparison_example_ratio=SEARCH_TEST,
         comparison_example_right_interval_N=[float(SEARCH_TEST*t) for t in n1[1]],
         work_upper_14_77=checks,full_work_inequality_count=11553,full_work_bound_count=4321,
         strict_contact_endpoint_margin={n:[float(min(v0[n])),float(min(v1[n]))] for n in strict_margin},
         grouped_physical_bounds_at_archive_coefficients={n:[a0[n],a1[n]] for n in a0},
         left_and_right_normal_bounds_at_archive_coefficients=[n0,n1],port_affine_checks=ports_info,
         accumulation="math.fsum on binary64 rounded products for original work, equilibrium and port main maps",
         math_total=12529,remaining=11471,sealed=["D-P"],
         roundoff_scope="standard binary64 normal-range arithmetic; binary-exact 1/8 used for scale example, no candidate vector",
         no_new_physical_witness=True)
    write("载荷转移比例与误差机读.json",d)
    print("ratio cap",upper,"lower per ratio",n1[1,0],"control",checks)
    print("ports endpoint envelope maxima", [max(max(r["bounds_at_archive_endpoints"]) for r in p["conservative_residual_group_bounds"].values()) for p in ports_info])

if __name__=="__main__":
    main()