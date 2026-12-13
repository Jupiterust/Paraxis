"""Frozen O7P7 kinematic chart with N16 transmission and quasistatic mass replacement."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from scipy.spatial.transform import Rotation

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
HP = BASE/"第六轮_O7P7水平足板_第二阶段配载诊断"
DR = BASE/"第六轮_CPE指定安装区高置同轴双驱动联合优化"
DF = BASE/"第六轮_O7P7双电机并联差动主动足踝候选"
sys.path[:0] = [str(HP), str(DR), str(DF)]
import hp_load as hp
import cpe_drive as cd
import differential as df

G = 9.81
MIRROR = np.diag([1., -1., 1.])
CAPS = np.r_[[11.16]*8,[10.]*4]
NAMES = [f"{s}_M{i}" for s in "LR" for i in range(1,5)] + [f"{s}_N16_{i}" for s in "LR" for i in (1,2)]
def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))
def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as handle:
        return list(csv.DictReader(handle))
def val(x):
    return hp.n.jsval(x)
def save(name, payload):
    tmp = OUT/(name+".tmp")
    tmp.write_text(json.dumps(payload,ensure_ascii=False,default=val,allow_nan=False,indent=2)+"\n",encoding="utf8")
    tmp.replace(OUT/name)

def configuration(files):
    cfg, bundle = hp.u.setup()
    spec = hp.jm.e.spec()
    anchors = read(files[14])["proof"]["rows"]
    handoff = read(files[15])
    board = read(files[33])["features"]
    stock = read(Path(next(p for p in read(files[34])["inputs"] if p.endswith("AA2_研究外形定义.json"))))["stock_mm"]
    st = hp.u.state(cfg,bundle,"L",anchors[0]["pose"],0.)
    seed = {}
    map_data = read(files[24])["maps"]
    for row in rows(files[25]):
        if row["seed"] != "N16":
            continue
        side = row["side"]
        i = int(side=="R")
        sigma = 1-2*i
        def vec(key):
            return np.array(json.loads(row[key]))
        fit = map_data[side]
        g = {x: np.array(fit[x]) for x in ("u","aw","nw","oC","R_native_to_comp")}
        g["rail"] = [(tag,np.array(p),np.array(ax),lo,hi,r,ri)
                     for tag,p,ax,lo,hi,r,ri in fit["rail"]]
        g.update(side=side,seed="N16",a=vec("crank_axes_math"),o=vec("drive_station_midpoints_m"),
                 physical_outward=vec("physical_drive_axis"),axis_sign=vec("theta_to_physical_sign"),
                 F=vec("fixed_F_comp_m"),branch=vec("E0_branch"),L=vec("L_eye_mm")*.001,rho_m=.024,
                 e=vec("output_crank_eye_E0_m")-vec("drive_station_midpoints_m"),
                 stock=stock,width_mm=120.,h_mm=24.,sole_points=np.array([[0.,sigma*.030,-.030],[0.,-sigma*.030,-.030]]))
        g["center"] = g["o"].mean(axis=0)
        g["v"] = np.cross(g["a"],g["e"])
        g["e0_q"], R, ep = foot_chart(st,i)
        pp,_ = df.points(g["e0_q"],g,side)
        assert np.max(abs(pp-vec("plate_eyes_comp_m")))<1e-10
        origin = hp.jm.rigid(st)[side]["joints_world_m"]
        g["neutral_joints"] = {k:R.T@(np.asarray(v)-ep) for k,v in origin.items()}
        profile = next(r for r in board if r["properties"].get("profile")=="HPT_slot32"
                       and r["properties"]["physical_leg"]==side)
        g["board_poly_m"] = np.asarray(profile["geometry"]["coordinates"][0][:-1])*.001
        assert abs((g["F"]-g["oC"])@g["R_native_to_comp"][:,2]-.229)<1e-11
        seed[side] = g
    return cfg,bundle,spec,anchors,handoff,seed

def foot_chart(st,i):
    r,p,y = st["angles"][i]
    R = st["orientation"][i]@df.rx(r)@df.ry(p)
    return np.array([p,(1-2*i)*r]), R, st["base"][i,1]

def state(ctx, side, index, pose=None, wheel=False):
    cfg,bd,_,anchors,handoff,_ = ctx
    if wheel:
        st,_ = hp.wheel_state(cfg,bd,handoff)
        return st,0.,None
    anchor = anchors[index]
    assert anchor["index"] == index
    x = np.array(anchor["pose"])*([1,-1,-1,1,-1,1] if side=="R" else 1)
    lift = anchor["lift_m"]
    return hp.u.state(cfg,bd,side,x if pose is None else pose,lift),lift,x

def local_derivative(q,points,host,i):
    p,r = q
    Py = df.ry(-p)
    D = np.zeros((len(points),3,2))
    if host != 2:
        D[:,:,0] = np.cross(-df.EY,points)
    if host == 0:
        D[:,:,1] = np.cross(-(1-2*i)*Py@df.EX,points-Py@df.Z)
    return D

def foot_geometry(st, seed, space=True):
    joints = hp.jm.rigid(st)
    result = []
    for i,side in enumerate("LR"):
        g = seed[side]
        q,R,E = foot_chart(st,i)
        k = df.inverse(g,q)
        f = dict(q=q,R=R,Ep=E,actual_joints={a:np.array(b) for a,b in joints[side]["joints_world_m"].items()})
        f["actual_joints"]["O"] = st["st"]["hip"][i]
        result.append(dict(g=g,q=q,R=R,E=E,k=k,f=f))
    for i,fc in enumerate(result):
        k,g,f = fc["k"],fc["g"],fc["f"]
        if k["stop"]:
            continue
        Q = np.array([.7,-.3])
        Jp = g["axis_sign"][:,None]*k["J"]
        zz = df.independent(g,fc["q"],k["theta_rad"],Q)
        fc["angle_deg"] = np.rad2deg(g["axis_sign"]*k["theta_rad"])
        fc["resolution"] = dict(rod_m=np.max(abs(k["residual_m"])), min_B=np.min(abs(k["B_m_rad"])),
                                 min_A=k["A_singular_m_rad"][-1],power_W=np.max(abs(zz["motor_power_W"]-zz["ankle_power_W"])),
                                 J_map_max=np.max(abs(zz["J"]-k["J"])),
                                 min_branch_rad=np.min(k["branch_separation_rad"]))
        fc["Jp"] = Jp
        fc["D_U"] = np.cross(g["a"],k["c_m"]-g["o"])[:,:,None]*k["J"][:,None,:]
        _,fc["D_V"] = df.points(fc["q"],g,g["side"])
        if space:
            f["neighbor"] = result[1-i]["f"]
            f["node"] = None
            # The commissioned interference proxies use the signed frozen rail and board.
            geo = cd.geometry(g,f,k,result[1-i]["g"])
            fc["space"] = dict(wheel=geo["min_wheel"],cpe=geo["min_cpe"],tight=geo["min_overall"],
                               pins=cd.pins(g,f,k),hits=[a for a in geo["axis_hits"] if a["solid_proxy_witness"]],
                               segmented=geo["segment_tight"],structure=geo["structure_tight"],
                               min_side_mm=geo["min_side_mm"],
                               fully_crossed=all(x["full_cross"] for x in geo["crossing"]))
    return result
def mass_book(st,ctx,feet,transfer=0):
    _,hw = hp.augmented(st,ctx[2])
    old, new = [], []
    for entry in st["mass_definition"]["parts"]:
        name = entry["part"]
        if name in {"L_足板","R_足板"}:
            continue
        if name == "remaining_chassis":
            entry = dict(entry,mass_kg=hw["remaining_after_kg"])
        row = dict(name=name,m=entry["mass_kg"],r=entry["CoM_world_m"],host=entry["basis"])
        old.append(row); new.append(row)
    removals = ("_motor_stator_rotor","_reduction_housing","_driven_flange")
    for i,fc in enumerate(feet):
        g,k,R,E = (fc[x] for x in ("g","k","R","E"))
        before,after = [],[]
        def part(name,kg,p,D,host):
            return dict(name=g["side"]+"_"+name,m=kg,r=E+R@p,local=p,D=D,host=host,side=g["side"])
        for entry in hw["parts"]:
            name = entry["part"]
            if name == "subtract archived sole":
                continue
            host = entry["mass_host_index"]
            p = R.T@(entry["world_CG_m"][i]-E)
            row = part(name,entry["used_kg_per_side"],p,
                       local_derivative(fc["q"],p[None,:],host,i)[0],("S","I","CPE")[host])
            before.append(row)
            if not name.endswith(removals):
                after.append(row)
        for j in range(2):
            no = str(j+1)
            after.append(part("驱动"+no,.210-transfer,g["o"][j]-.008*g["physical_outward"][j],np.zeros((3,2)),"CPE"))
            after.append(part("曲柄"+no,.020,(g["o"][j]+k["c_m"][j])/2,fc["D_U"][j]/2,"曲柄"))
            after.append(part("长杆"+no,.040+transfer,(k["c_m"][j]+k["p_m"][j])/2,
                              (fc["D_U"][j]+fc["D_V"][j])/2,"长杆"))
        after.extend((part("支承桥",.080,(g["center"]+g["F"])/2,np.zeros((3,2)),"CPE"),
                      part("夹具",.030,g["F"],np.zeros((3,2)),"CPE")))
        assert abs(sum(p["m"] for p in before)-sum(p["m"] for p in after))<1e-12
        fc["old_parts"],fc["new_parts"]=before,after
        old+=before; new+=after
    result=[]
    for records in (old,new):
        total = sum(p["m"] for p in records)
        first = sum(np.multiply(p["m"],p["r"]) for p in records)
        first_check = np.array([p["m"] for p in records])@np.array([p["r"] for p in records])
        assert abs(total-15.)<=1e-9 and np.max(abs(first-first_check))<=1e-9
        result.append(dict(mass_kg=total,first_kgm=first,CG_m=first/total,parts=records,
                           gravity_world_origin=np.r_[[0.,0.,-G*total],np.cross(first,[0.,0.,-G])]))
    assert np.max(abs(result[0]["CG_m"]-hw["CoM_world_m"]))<1e-10
    return result

def prepare(st,ctx,feet,mode,weak=None,left_eq=None,weak_range=None,transfer=0,caps=CAPS):
    mass = mass_book(st,ctx,feet,transfer)
    def book(state):
        with hp.temporary_model("slot_mass"):
            return hp.n.build(state,ctx[1][0],mode,ctx[1][3],reference="local_CPE",mass=15.,method="body_only",
                              targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)] if mode==("WA","WA") else ())
    sys0 = book(dict(st,st=dict(st["st"],cg=mass[1]["CG_m"])))
    count = sys0["point_count"]
    xyz = np.array([p[3] for p in sys0["points"]])
    dims = len(sys0["obj"])
    legs = np.asarray([p[0] for p in sys0["points"]])
    roles = np.asarray([p[1] for p in sys0["points"]])
    leg_state = st["st"]
    gravity0 = sys0["gravity"].copy()
    gravity1 = gravity0.copy()
    matrix = np.zeros((12,dims))
    matrix[:8] = sys0["motor"]
    cell = [-1]*count
    for i,fc in enumerate(feet):
        k,g,R,E = (fc[key] for key in ("k","g","R","E"))
        z = R.T@[0.,0.,-G]
        sl = slice(4*i,4*i+4)
        for parts,grav in ((fc["old_parts"],gravity0),(fc["new_parts"],gravity1)):
            unit_weight = np.array([p["m"] for p in parts])
            weighted_force = np.array([0.,0.,-G*(unit_weight.sum()-.180)])
            weighted_moment = sum(np.cross(p["r"]-E,[0.,0.,-G*p["m"]]) for p in parts)
            old_board = st["stance"][i]+st["orientation"][i]@hp.n.FOOT_CG
            weighted_moment -= np.cross(old_board-E,[0.,0.,-.180*G])
            grav[sl] += leg_state["dec"][i]@(leg_state["J"][i,3].T@weighted_force
                                                      + leg_state["AA"][i].T@weighted_moment)
        qg = np.array([sum(p["D"].T@(p["m"]*z) for p in fc["old_parts"]),
                       sum(p["D"].T@(p["m"]*z) for p in fc["new_parts"])])
        fc["g_Q"] = qg
        active = np.flatnonzero((legs==i)&(roles==0))
        if len(active):
            assert len(active)==720
            local = (xyz[active]-E)@R
            force_D = np.einsum("ij,njk->nik",R,local_derivative(fc["q"],local,0,i))
            mc = np.linalg.solve(fc["Jp"].T,force_D.transpose((2,0,1)).reshape(2,-1))
            cols=(3*active[:,None]+[0,1,2]).ravel()
            matrix[8+2*i:10+2*i,cols] = mc
            for j,col in enumerate(active):cell[col]=720*i+j
    gravity0 = np.r_[gravity0,*(np.linalg.solve(fc["Jp"].T,fc["g_Q"][0]) for fc in feet)]
    gravity1 = np.r_[gravity1,*(np.linalg.solve(fc["Jp"].T,fc["g_Q"][1]) for fc in feet)]
    bounds = list(sys0["bounds"])
    for i,a in enumerate(sys0["points"]):
        if a[1] != 0:
            continue
        if a[-1] < 1.e-10 or a[0] == weak:
            bounds[3*i:3*i+3] = [(0.,0.)]*3
        else:
            bounds[3*i+2] = (0.,.8*a[-1])
    eq,eb = sys0["eq"],sys0["b"]
    if left_eq is not None:
        eq=np.vstack((eq,sys0["force"][0,0,2]))
        eb=np.r_[eb,left_eq]
    zone=sys0["ub"][8*count+16:]
    zb=sys0["u"][8*count+16:]
    if weak_range is not None:
        leg, low, high = weak_range
        zf = sys0["force"][leg,0,2]
        zone=sparse.vstack((zone,zf,-zf),format="csr")
        zb=np.r_[zb,high,-low]
    base_matrices=sparse.vstack((sys0["ub"][:8*count],zone),format="csr")
    cap_policy=np.copy(caps)
    obj=np.zeros(dims);obj[-1]=-1.
    mat=sparse.vstack((base_matrices, matrix-obj*cap_policy[:,None], -matrix-obj*cap_policy[:,None]),format="csr")
    rhs=np.r_[sys0["u"][:8*count],zb,cap_policy-gravity1,cap_policy+gravity1]
    return dict(st=st,feet=feet,system=sys0,mass=mass,xyz=xyz,legs=legs,roles=roles,cell=np.array(cell),
                gravity0=gravity0,gravity1=gravity1,matrix=matrix,eq=eq,b=eb,ub=mat,u=rhs,
                bounds=bounds[:-1]+[(0.,1.)],obj=obj,mode=mode,cap=cap_policy,weak=weak)
def axis_support(g, i, force, moment):
    a = g["physical_outward"][i]
    axial = np.dot(a,force)*a
    radial = force-axial
    far = (np.cross(a,moment)+.012*radial)/.018
    near = -force-far
    torque = -np.dot(a,moment)*a
    return dict(near=near,far=far,near_radial_N=np.linalg.norm(near+axial),
                axial_N=np.dot(a,force),output_holding_Nm=torque,
                force_res=force+near+far,
                moment_res=moment+np.cross(.012*a,near)+np.cross(.030*a,far)+torque)

def ankle_independent(fc, cf, moments, i):
    g,k,q,R,E = (fc[x] for x in ("g","k","q","R","E"))
    z=R.T@[0.,0.,-G]
    cf=R.T@cf
    moments=R.T@moments
    ext_Q=np.array([-moments[1], -(1-2*i)*(df.ry(-q[0])@df.EX)@(moments-np.cross(df.ry(-q[0])@df.Z,cf))])
    parts=fc["new_parts"]
    attach={host:[x for x in parts if x["host"]==host] for host in ("S","I","长杆","曲柄","CPE")}
    sole_and_i=attach["S"]+attach["I"]
    def wrench(pp,point):
        return np.r_[sum([p["m"]*z for p in pp],np.zeros(3)),
                     sum([np.cross(p["local"]-point,p["m"]*z) for p in pp],np.zeros(3))]
    pp,U=df.physical_coords(q,g,k["theta_rad"])
    n=(pp-U)/np.linalg.norm(pp-U,axis=1,keepdims=True)
    arm=np.cross(pp,n)
    Ry=df.ry(-q[0])
    A=np.stack((-arm@df.EY,-(1-2*i)*np.cross(pp-Ry@df.Z,n)@(Ry@df.EX)),axis=1)
    weight=np.array([p["m"]*z for p in attach["长杆"]])
    rodsq=np.einsum("nji,nj->i",fc["D_V"],weight/2)
    Qs=sum(p["D"].T@(p["m"]*z) for p in sole_and_i)
    load=np.linalg.solve(A.T,-ext_Q-Qs-rodsq)
    onU = -load[:,None]*n+weight/2
    onV = load[:,None]*n+weight/2
    rod_res = -onU-onV+weight
    urm = np.cross(pp-U,-onV)+np.cross((pp-U)/2,weight)
    F_o = onU+np.array([p["m"]*z for p in attach["曲柄"]])
    M_o = np.cross(U-g["o"],onU)+np.cross((U-g["o"])/2,F_o-onU)
    axes=[axis_support(g,j,F_o[j],M_o[j]) for j in range(2)]
    tau=np.array([a["output_holding_Nm"]@v for a,v in zip(axes,g["physical_outward"])])
    F_joint = np.r_[F_o.sum(axis=0), (M_o+np.cross(g["o"]-g["F"],F_o)).sum(axis=0)]
    fixed = [x for x in attach["CPE"] if x["name"].split("_",1)[1] in {"驱动1","驱动2","支承桥","夹具"}]
    F_joint += wrench(fixed,g["F"])
    Em = np.r_[cf+onV.sum(axis=0), moments+np.cross(pp,onV).sum(axis=0)]+wrench(sole_and_i,np.zeros(3))
    Roll = Em-wrench(attach["I"],np.zeros(3))
    roll_frame = Ry@df.Z
    Roll[3:] -= np.cross(roll_frame,Roll[:3])
    closure = Em+F_joint+np.r_[np.zeros(3),np.cross(g["F"],F_joint[:3])]
    closure += wrench([p for p in attach["CPE"] if p not in fixed],np.zeros(3))
    closure -= np.r_[cf,moments]+wrench(parts,np.zeros(3))
    yaw_axis = R.T@fc["yaw_axis_world"]
    return dict(tau=tau,U=U,V=pp,rod_force_on_rod_U=-onU,rod_force_on_rod_V=-onV,rod_pressure_N=load,
                rod_lateral_each_N=weight/2-n*np.einsum("ij,ij->i",weight/2,n)[:,None],
                rod_force_res_N=rod_res,rod_moment_res_Nm=urm, O_on_support=np.c_[F_o,M_o],
                support=axes,F_on_CPE=F_joint,E_on_CPE=Em,roll_S_on_I=Roll,
                yaw_on_CPE_Nm=yaw_axis@Em[3:],E_map_res=closure,
                passive_Roll_Nm=(Ry@df.EX)@Roll[3:],passive_Pitch_Nm=Em[4],
                frame="O1/O2/F/E and reactions in proper E-based computational CPE coordinates",
                R_comp_to_world=R,E_world_m=E,O_comp_m=g["o"],F_comp_m=g["F"])

def evaluate(prob,x):
    st,p,mass=prob["st"],prob["system"],prob["mass"]
    nums=x[:-1].reshape(-1,3)
    world=prob["xyz"]
    force=np.zeros((2,3,3))
    contact_mE=np.zeros_like(force)
    fs=np.zeros((1440,3))
    mask=prob["cell"]>=0
    fs[prob["cell"][mask]]=nums[mask]
    for j,(i,r) in enumerate(zip(prob["legs"],prob["roles"])):
        force[i,r]+=nums[j]
        contact_mE[i,r]+=np.cross(world[j]-st["E"][i],nums[j])
    floating=np.r_[nums.sum(axis=0),np.cross(world,nums).sum(axis=0)]+mass[1]["gravity_world_origin"]
    tau=-prob["gravity1"]-prob["matrix"]@x
    leg=np.zeros((2,4))
    outputs=[]
    for i,fc in enumerate(prob["feet"]):
        fc["yaw_axis_world"]=st["axes"][i,2]
        outputs.append(ankle_independent(fc,force[i,0],contact_mE[i,0],i))
        retained=fc["new_parts"]
        for part in retained:
            contact_mE[i,0]+=np.cross(part["r"]-st["E"][i],[0.,0.,-G*part["m"]])
        contact_mE[i,0]+=np.cross(st["E"][i]-st["st"]["xyz"][i,3],force[i,0])
        shape=st["st"]
        v=shape["dec"][i]
        worldmap=shape["J"][i,3].T@(force[i,0]+[0.,0.,-G*(sum(e["m"] for e in retained)-.180)])
        worldmap+=shape["AA"][i].T@contact_mE[i,0]
        for role in (1,2):
            cen=shape["xyz"][i,role+3]
            worldmap+=shape["J"][i,role+3].T@force[i,role]
            m_at_cen=contact_mE[i,role]-np.cross(cen-st["E"][i],force[i,role])
            worldmap+=shape["AA"][i].T@m_at_cen
        leg[i]=-shape["gravity"][i]-v@worldmap
    def mx(z):
        return float(np.max(abs(z)))
    eq=mx(prob["eq"]@x-prob["b"])
    ub=max(0.,np.max(prob["ub"]@x-prob["u"]))
    bound=max([0.]+[max(0.,lo-v if lo is not None else 0.,v-hi if hi is not None else 0.)
                     for (lo,hi),v in zip(prob["bounds"],x)])
    area=hp.CELLDATA["HPT_slot32"][1]
    pressure=np.divide(fs[:,2],np.tile(1000*area,2),out=np.zeros(1440),where=np.tile(area>0,2))
    oct_xy=np.array([np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)])
    fac=(nums[nums[:,2]>1.e-7,:2]@oct_xy).T/(.45*np.cos(np.pi/8)*nums[nums[:,2]>1.e-7,2])
    co=[]
    for i in range(2):
        normal=fs[720*i:720*(i+1),2]
        if np.all(normal==0.):
            co.append(None)
        else:
            xy=(normal@hp.CELLDATA["HPT_slot32"][0])/normal.sum()
            co.append(dict(xy_m=xy[:2],edge_mm=1000*min(xy[0]+.15,.03-xy[0],xy[1]+.05,.05-xy[1])))
    ge=prob["weak"]
    weak_load=np.sum(abs(fs[720*ge:720*(ge+1)])) if ge is not None else 0.
    errors=dict(float_force=mx(floating[:3]),float_moment=mx(floating[3:]),
                legs=mx(leg.ravel()-tau[:8]),ankle=mx(np.r_[outputs[0]["tau"],outputs[1]["tau"]]-tau[8:]),
                rodf=max(mx(o["rod_force_res_N"]) for o in outputs),rodm=max(mx(o["rod_moment_res_Nm"]) for o in outputs),
                assembly=max(mx(o["E_map_res"]) for o in outputs),
                passive=max(abs(o[k]) for o in outputs for k in ("passive_Roll_Nm","passive_Pitch_Nm")),
                eq=eq,ub=ub,bound=bound,weak=weak_load)
    limits=dict(float_force=1e-5,float_moment=1e-6,legs=1e-6,ankle=1e-6,rodf=1e-5,rodm=1e-6,
                assembly=1e-6,passive=1e-6,eq=1e-5,ub=1e-7,bound=1e-7,weak=0.)
    caps=prob["cap"]-abs(tau)
    ok=all(e<=limits[k] for k,e in errors.items()) and min(caps)>=-1e-7 and max(pressure)<=80.+1e-6
    ok = bool(ok and np.max(fac,initial=0.)<=1.+1.e-7 and
              min((o["edge_mm"] for o in co if o is not None),default=100.)>=5.-1e-6)
    return dict(pass_=ok,checks=errors,limits=limits,torque=tau,margin=caps,force_world_by_contact_role=force,
                floating=floating,axes_deg=st["motor_deg"],N16_deg=np.r_[tuple(f["angle_deg"] for f in prob["feet"])].ravel(),
                foot_gaps_m=st["pressure_lowest_m"],wheel_gaps_m=st["wheel_gaps"],cop=co,
                friction_facet=np.max(fac,initial=0.),pressure_peak_kPa=max(pressure),support=outputs,
                slot_contact_force=fs,contact_xyz_m=world,group=prob["mode"])
