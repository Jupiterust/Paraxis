"""Repeatable fixed-pose O7P7 contact diagnostics. No CAD or pose search."""
import csv
import hashlib
import inspect
import json
import os
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
import scipy

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
JM=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"
HP=BASE/"第六轮_O7P7水平足板_第一阶段SolidWorks"
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7水平足板专项_第二阶段配载诊断"
TASK=TASKS/(STEM+"正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
HANDOFF=JM/"实体_路径变换同帧扳手和轮式定姿.json"
MASS_FILE=HP/"HP_板件变化与质量对照.csv"
GEO=HP/"HP_材料边界与镜像扫掠投影.geojson"
WHEEL="O7P7-AA2-JM-v1.0/wheel/0"
LIMIT={"A":60,"B":160,"C":120,"D":60}
GROUPS=("original","slot_only","slot_mass")
TOL=1.e-7
PRESSURE=80.
PRIOR=11184
sys.path.insert(0,str(JM))
import jm_handoff as jm
u,rc,rm,n=jm.u,jm.rc,jm.rm,jm.n
D=rm.D
GRID,AREA0=D.mask_grid("original")
CELLS=len(GRID)
CAP=11.16
G=9.81
old_local_state=rc.local_state
old_mask=D.mask_grid

def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def save(name,value):
    n.dump(OUT/name,value)

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def csv_in(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def csv_out(name,data):
    if not data:
        return
    keys=list(data[0])
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys)
        w.writeheader()
        for row in data:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in row.items()})

def stamp():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")

def append(name,row):
    with (OUT/name).open("a",encoding="utf-8") as f:
        f.write(json.dumps(row,ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def journal():
    p=OUT/"求解调用账.jsonl"
    return [json.loads(s) for s in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []

class Budget:
    def lp(self,pack,label,problem,method="highs-ipm"):
        entries=journal()
        local=sum(r["package"]==pack for r in entries)
        if local>=LIMIT[pack] or len(entries)>=400 or PRIOR+len(entries)>=24000:
            raise RuntimeError(f"{pack} budget exhausted")
        call=dict(id=len(entries)+1,package=pack,local_call=local+1,label=label,method=method,
                  variables=len(problem["obj"]),time=stamp())
        append("求解调用账.jsonl",call)
        status="exception"
        nit=None
        try:
            sol=linprog(problem["obj"],A_eq=problem["eq"],b_eq=problem["b"],
                    A_ub=problem["ub"],b_ub=problem["u"],bounds=problem["bounds"],
                    method=method,options=dict(time_limit=16.,primal_feasibility_tolerance=1.e-9,
                                               dual_feasibility_tolerance=1.e-9))
            status,nit=int(sol.status),int(sol.nit)
            return sol
        finally:
            append("求解返回账.jsonl",dict(call,status=status,iterations=nit,return_time=stamp()))

def clip(poly,axis,v,sign):
    ans=[]
    for a,b in zip(poly,poly[1:]+poly[:1]):
        da,db=sign*(a[axis]-v),sign*(b[axis]-v)
        if da>=0:
            ans.append(a)
        if (da<0<=db) or (db<0<=da):
            frac=da/(da-db)
            ans.append([a[i]+frac*(b[i]-a[i]) for i in (0,1)])
    return ans

def area_xy(poly):
    if len(poly)<3:
        return 0.,np.zeros(2)
    xy=np.asarray(poly)
    # Translate near the cell before taking moments of small clipped pieces.
    origin=xy[0].copy()
    xy=xy-origin
    nxt=np.roll(xy,-1,axis=0)
    c=xy[:,0]*nxt[:,1]-xy[:,1]*nxt[:,0]
    a=sum(c)/2
    if abs(a)<1.e-12:
        return 0.,np.zeros(2)
    return abs(a),origin+(c@(xy+nxt))/(6*a)

def build_cells():
    features=read(GEO)["features"]
    there={}
    for name in ("sole_frozen","HPT_slot32"):
        both=[]
        for side in ("L","R"):
            f=next(x for x in features if x["properties"].get("profile")==name and x["properties"]["physical_leg"]==side)
            assert f["geometry"]["type"]=="Polygon" and len(f["geometry"]["coordinates"])==1
            source=f["geometry"]["coordinates"][0][:-1]
            local=GRID.copy()*1000
            areas=[]
            for i,(x,y,_) in enumerate(local):
                poly=source[:]
                for axis,bound,sign in ((0,x-2.5,1),(0,x+2.5,-1),(1,y-2.5,1),(1,y+2.5,-1)):
                    if poly:
                        poly=clip(poly,axis,bound,sign)
                a,centroid=area_xy(poly)
                if a:
                    local[i,:2]=centroid
                areas.append(a)
            both.append((local/1000,np.array(areas)/1.e6))
        a,b=both
        assert np.allclose(a[1],b[1],rtol=0,atol=1.e-12) and np.allclose(a[0],b[0],atol=1.e-12)
        there[name]=a
    assert np.max(abs(there["sole_frozen"][0]-GRID))<1.e-12
    assert np.max(abs(there["sole_frozen"][1]-AREA0))<1.e-12
    xy,area=there["HPT_slot32"]
    assert abs(sum(area)*1.e6-17360.)<1.e-7
    cut=np.flatnonzero(area<AREA0-1.e-12)
    # Independent rectangle subtraction and first-moment formula.
    for i,(x,y,_) in enumerate(GRID*1000):
        a0,a1=max(x-2.5,-150),min(x+2.5,-130)
        b0,b1=max(y-2.5,-16),min(y+2.5,16)
        rmv=max(0,a1-a0)*max(0,b1-b0)
        remaining=25-rmv
        assert abs(area[i]*1.e6-remaining)<1.e-8
        if remaining:
            xy0=(25*np.array([x,y])-rmv*np.array([(a0+a1)/2,(b0+b1)/2]))/remaining
            assert max(abs(xy[i,:2]*1000-xy0))<1.e-8
    assert len(cut)==32 and sum(area==0)==24
    return there

CELLDATA=build_cells()
MASS_DELTA=np.array(json.loads(next(a["CAD_local_CoM_delta_mm"] for a in csv_in(MASS_FILE) if a["profile"]=="HPT_slot32")))
assert abs(MASS_DELTA[0]-2.949308755760377)<1.e-9 and abs(MASS_DELTA[1:]).max()<1.e-12
MASS_DELTA=np.array([MASS_DELTA[0],0,0])/1000
NEW_MASS=.18*17360/18000
assert abs(NEW_MASS-.1736)<1.e-12

def augmented(st,spec,update=None):
    st1,hw=old_local_state(st,spec,update)
    ori=st["orientation"]
    old_pos=st["stance"]+ori@n.FOOT_CG
    new_pos=st["stance"]+ori@(n.FOOT_CG+MASS_DELTA)
    dm=NEW_MASS-.18
    # Signed delta of the archived lumped 0.180 kg sole; positive chassis offset is fixed to the chassis.
    df=np.tile([0.,0.,-G*dm],(2,1))
    f_old=np.tile([0.,0.,-G*.18],(2,1))
    f_new=np.tile([0.,0.,-G*NEW_MASS],(2,1))
    m=np.cross(new_pos-st["E"],f_new)-np.cross(old_pos-st["E"],f_old)
    axes,pivots=st["axes"],st["base"]
    local=(axes*(np.cross(new_pos[:,None]-pivots,f_new[:,None])-
                 np.cross(old_pos[:,None]-pivots,f_old[:,None]))).sum(axis=-1)
    v=st["st"]
    upper=np.einsum("lij,lj->li",v["dec"],
                    np.einsum("lki,lk->li",v["J"][:,3],df)+np.einsum("lki,lk->li",v["AA"],m)).ravel()
    chassis=hw["reduced_fixed_body_world_com_m"]
    dfirst=NEW_MASS*new_pos.sum(axis=0)-.18*old_pos.sum(axis=0)-2*dm*chassis
    first=hw["first_moment_kgm"]+dfirst
    body_roll=np.rad2deg(st["angles"])
    hw=dict(hw,parts=hw["parts"]+[
            dict(part="subtract archived sole",used_kg_per_side=-.18,world_CG_m=old_pos,mass_host_index=0),
            dict(part="add A sole",used_kg_per_side=NEW_MASS,world_CG_m=new_pos,mass_host_index=0)],
            remaining_after_kg=hw["remaining_after_kg"]-2*dm,
            first_moment_kgm=first,CoM_world_m=first/15.,
            extra_at_E_force_N=hw["extra_at_E_force_N"]+df,
            extra_at_E_couple_Nm=hw["extra_at_E_couple_Nm"]+m,
            extra_power_Jacobian_Nm=hw["extra_power_Jacobian_Nm"]+upper,
            extra_ankle_gravity_projection_Nm=hw["extra_ankle_gravity_projection_Nm"]+local,
            local_axis_distal_added_mass_kg=hw["local_axis_distal_added_mass_kg"]+dm,
            slab_delta=dict(old_pos_m=old_pos,new_pos_m=new_pos,delta_local_m=MASS_DELTA,delta_kg_each=dm,
                body_restored_kg=-2*dm,body_restore_world_m=chassis,first_moment_delta_kgm=dfirst,
                eight_gravity_correction_Nm=-upper,ankle_gravity_correction_Nm=local,
                E_force_delta_N=df,E_couple_delta_Nm=m))
    return dict(st1,st=dict(st1["st"],cg=hw["CoM_world_m"])),hw

@contextmanager
def temporary_model(group):
    if group!="original":
        def fixed_grid(shape,full=True):
            return CELLDATA["HPT_slot32"] if shape=="original" and full else old_mask(shape,full)
        D.mask_grid=fixed_grid
    if group=="slot_mass":
        rc.local_state=augmented
    try:
        yield
    finally:
        D.mask_grid=old_mask
        rc.local_state=old_local_state

def geometry_check(st,f):
    src=f["exchange"]
    if (reason:=u.geom(st,f["side"],f["lift_m"])):
        return reason
    if np.max(abs(st["theta_deg"]-90))>10+1.e-7:
        return "theta limit"
    for j,s in enumerate(("L","R")):
        p=src["actual"][s]["footplate"]
        if np.max(abs(st["orientation"][j]-p["R_world_from_local"]))>1.e-8 or abs(st["orientation"][j][:,2]-[0,0,1]).max()>1.e-8:
            return "sole orientation mismatch"
        if np.max(abs(st["stance"][j]-p["origin_world_m"]))>1.e-7:
            return "sole reference mismatch"
    if np.max(abs(st["motor_deg"]-src["active_relative_deg"]))>1.e-6:
        return "active angle mismatch"
    if np.max(abs(np.rad2deg(st["angles"])-src["paired_ankle_local_deg"]))>1.e-6:
        return "local ankle angle mismatch"
    if np.min(st["wheel_gaps"])<=u.VOLUMES["position_m"]:
        return "foot-path wheel contact mismatch"
    return None

def pressure_model(st,frame,group,bd,spec):
    with temporary_model(group):
        mat,ids,hw,h,s0=rc.build(st,bd,frame["side"],frame["zero"],frame["lift_m"],spec,"actual")
    if mat is None:
        raise ValueError("no feasible contact geometry")
    group_cells=CELLDATA["sole_frozen" if group=="original" else "HPT_slot32"]
    for i,(leg,role,band,world,cap) in enumerate(mat["points"]):
        area=group_cells[1][ids[i]%CELLS]
        assert role==0 and abs(cap-100000*area)<1.e-9
        if area==0.:
            mat["bounds"][3*i:3*i+3]=[(0.,0.)]*3
    # Match archived event load shares. Enforce 0 and 147.15 directly in the exact one-foot cases.
    desired=np.asarray(frame["foot_load_N"])[:,2].copy()
    if frame["index"]==0:
        desired[:]=73.575
    if frame["zero"]:
        desired[:]=0.
        desired[u.support(frame["side"])]=147.15
    assert abs(sum(desired)-147.15)<1.e-7
    # Right share follows force equilibrium; one extra equality gives full rank.
    mat=dict(mat,eq=np.vstack([mat["eq"],mat["force"][0,0,2]]),b=np.r_[mat["b"],desired[0]])
    return mat,ids,hw,h,s0,desired

def epigraph_pressure(mat,areas):
    # One pressure variable in kPa and one upper-bound row for each supported positive-area cell.
    active=[i for i,a in enumerate(areas) if a>0 and mat["bounds"][3*i+2][1]>0]
    N=len(mat["obj"]); z=sparse.csr_matrix
    cp=sparse.coo_matrix(([1.]*len(active)+[-1000*areas[i] for i in active],
             (list(range(len(active)))*2,[3*i+2 for i in active]+[N]*len(active))),shape=(len(active),N+1)).tocsr()
    return dict(eq=sparse.hstack([mat["eq"],z((len(mat["b"]),1))],format="csr"),b=mat["b"],
                ub=sparse.vstack([sparse.hstack([mat["ub"],z((len(mat["u"]),1))]),cp],format="csr"),
                u=np.r_[mat["u"],np.zeros(len(active))],bounds=mat["bounds"]+[(0.,PRESSURE)],
                obj=np.r_[np.zeros(N),1.])

def basis(stage,key,group,mat,ids,grid,reference,log,method="highs-ipm",polish=False):
    areas=grid[1][ids%CELLS]
    obj=epigraph_pressure(mat,areas)
    sol=log.lp(stage,f"{key}/{group}/min_peak_pressure",obj,method)
    if not sol.success and sol.status not in (2,):
        sol=log.lp(stage,f"{key}/{group}/retry_alternate",obj,"highs-ds" if method=="highs-ipm" else "highs-ipm")
    if not sol.success:
        return None,dict(status=int(sol.status),message=sol.message)
    x=sol.x[:-1]
    optimum=sol.x[-1]
    if polish:
        cap=min(PRESSURE,optimum+1.e-6)
        b=list(mat["bounds"])
        for i,a in enumerate(areas):
            b[3*i+2]=(0.,min(b[3*i+2][1],1000*a*cap))
        closer=u.proximity(dict(mat,bounds=b),ids,reference,weight_motor=0.)
        tied=log.lp(stage,f"{key}/{group}/nearest_archived_grid_at_peak",closer,method)
        if tied.success:
            x=tied.x[:len(mat["obj"])]
    return x,dict(status=0,minimum_peak_kPa=optimum,method=method,polish_requested=polish)


def ref_grid(f):
    return np.asarray(f["ground_grid_N"]).reshape(2*CELLS,3)

def direct(st,mat,ids,force,hw,group,foot_only):
    # Independently re-sum world contact, support-face margins and all virtual work.
    # Use explicit loops and the frozen analytic geometric Jacobians rather than LP constraint rows.
    actual=np.asarray(force[:-1]).reshape(-1,3)
    parts=np.asarray([p[3] for p in mat["points"]])
    sides=np.array([p[0] for p in mat["points"]])
    roles=np.array([p[1] for p in mat["points"]])
    masses=rm.masses(st,jm.e.spec())
    E=np.asarray(st["E"])
    centers=np.asarray(st["st"]["xyz"])
    fsole=np.zeros((2,3)); msole=np.zeros((2,3))
    ankles=np.zeros((2,3)); gr_jac=[]
    ef=np.zeros((2,3)); em=np.zeros((2,3))
    loads=np.zeros((2,3,3)); wtor=np.zeros(2)
    cop=[None,None]; cop_edges=[None,None]; region=[]
    friction=[]; wheel_bands=np.zeros((2,2)); drive=[]
    points_rows=[]
    for j,(side,pos,rot) in enumerate(zip("LR",st["stance"],st["orientation"])):
        v=st["st"]; J=v["J"][j]; AA=v["AA"][j]
        kg=NEW_MASS if group=="slot_mass" else .18
        off=n.FOOT_CG+(MASS_DELTA if group=="slot_mass" else np.zeros(3))
        cg=pos+rot@off
        gf=np.array([0.,0.,-G*kg])
        mf_g=np.cross(cg-E[j],gf)
        motor=v["gravity"][j].copy()
        # Baseline distributed gravity already includes the old lumped sole at E.
        motor+=v["dec"][j]@(AA.T@mf_g+J[3].T@(gf-[0.,0.,-.18*G]))
        motor+=masses["extra_power_Jacobian_Nm"].reshape(2,4)[j]
        for pt in np.flatnonzero(sides==j):
            role=roles[pt]; f=actual[pt]
            center=centers[j,3+role]
            torque=(parts[pt]-center)
            motor+=v["dec"][j]@(J[3+role].T@f+AA.T@np.cross(torque,f))
            loads[j,role]+=f
            if role==0:
                fsole[j]+=f
                msole[j]+=np.cross(parts[pt]-E[j],f)
            if role==1:
                tau=v["gg"]["norm"][0][j]@np.cross(torque,f)
                wtor[j]+=tau
            if role==2:
                wheel_bands[j,mat["points"][pt][2]]+=f[2]
            if f[2]>1.e-7:
                # Separate inscribed facet utilization and circular Coulomb ratio.
                xy=np.deg2rad(np.arange(8)*45)
                facet=max(np.cos(xy)*f[0]+np.sin(xy)*f[1])/(.45*np.cos(np.pi/8)*f[2])
                friction.append([facet,np.linalg.norm(f[:2])/(.45*f[2])])
        gr_jac.extend(-motor)
        e_normal=msole[j]+mf_g
        e_force=fsole[j]+gf
        for ax in range(3):
            mom=(e_normal+np.cross(E[j]-st["base"][j,ax],e_force))
            ank=st["axes"][j,ax]@mom
            ankles[j,ax]=-ank-masses["extra_ankle_gravity_projection_Nm"][j,ax]
        ef[j]=e_force+masses["extra_at_E_force_N"][j]
        em[j]=e_normal+masses["extra_at_E_couple_Nm"][j]
        if fsole[j,2]>1.e-7:
            cut=(sides==j)&(roles==0)
            cop[j]=list(actual[cut,2]@parts[cut]/fsole[j,2])
            xy=(np.array(cop[j])-pos)@rot
            cop_edges[j]=1000.*min(xy[0]+.15,.03-xy[0],xy[1]+.05,.05-xy[1])
        if foot_only:
            xy,area=CELLDATA["sole_frozen" if group=="original" else "HPT_slot32"]
            full=np.zeros((CELLS,3))
            for k in np.flatnonzero(sides==j):
                full[ids[k]%CELLS]=actual[k]
            normal=full[:,2]
            pressure=np.divide(normal,1000*area,where=area>0,out=np.zeros_like(normal))
            # Archived geometry defines the 22 mm heel band and x >= -17 mm forefoot.
            # Grid-aligned regional assignment for full resultant; strips inside boundary cells use uniform traction.
            loc=GRID[:,:2]*1000
            full_xy=xy[:,:2]*1000
            notch=(group!="original")
            fractions=np.zeros((4,CELLS))
            for k,(x,y) in enumerate(loc):
                def effective(xlo,xhi,ylo,yhi):
                    xa,xb=max(x-2.5,xlo),min(x+2.5,xhi)
                    ya,yb=max(y-2.5,ylo),min(y+2.5,yhi)
                    box=max(0,xb-xa)*max(0,yb-ya)
                    return box-(max(0,min(xb,-130)-max(xa,-150))*max(0,min(yb,16)-max(ya,-16)) if notch and box else 0.)
                area_mm=area[k]*1.e6
                if area_mm>0:
                    fractions[:3,k]=np.array([effective(-17,30,-50,50),effective(-150,-128,-50,0),
                                               effective(-150,-128,0,50)])/area_mm
                    fractions[3,k]=1.-sum(fractions[:3,k])
                points_rows.append((side,k,area_mm,full_xy[k,0],full_xy[k,1],
                                    full[k],pressure[k],bool(np.any((ids==j*CELLS+k)))))
            labels=["forefoot","heel_y_negative","heel_y_positive","midfoot"]
            region.append([dict(physical_leg=side,region=key,area_mm2=1.e6*(f@area),
                                force_N=f@full,peak_kPa=float(max(pressure[f>1.e-9],default=0.)))
                           for key,f in zip(labels,fractions)])
    first=np.asarray(hw["first_moment_kgm"])
    resultant=actual.sum(axis=0)
    global_m=np.cross(parts,actual).sum(axis=0)+np.cross(first,[0,0,-G])
    f_error=resultant-[0,0,15*G]
    facets,ratio=max((a for a,b in friction),default=0.),max((b for a,b in friction),default=0.)
    aq=np.deg2rad((np.arange(32)+.5)*360/32)
    util=np.stack([np.cos(aq),np.sin(aq)],axis=1)@(ankles[:,:2]/[5.,21.]).T
    checks=dict(force_global_error_N=max(abs(f_error)),moment_global_error_Nm=max(abs(global_m)),
                leg_map_error_Nm=max(abs(np.asarray(gr_jac)+mat["motor"]@force+mat["gravity"])),
                ankle_map_error_Nm=float(abs(ankles-(-mat["q"]-mat["qF"]@force).reshape(2,3)).max()),
                actual_pressure_peak_kPa=max((v[6] for v in points_rows),default=None),
                max_bound_violation=max([0.]+[max(0.,a-x if a is not None else 0.,x-b if b is not None else 0.)
                    for x,(a,b) in zip(force,mat["bounds"])]),
                max_row_violation=max(0.,float(max(mat["ub"]@force-mat["u"]))),
                max_eq_residual=max(abs(mat["eq"]@force-mat["b"])))
    return dict(checks=checks,foot_ground=loads[:,0],CoP_world_m=cop,CoP_edge_mm=cop_edges,
                leg_net_Nm=gr_jac,leg_peak_Nm=max(abs(np.asarray(gr_jac))),
                ankle_signed_Nm=ankles,yaw_on_CPE_Nm=-ankles[:,2],E_force_on_CPE_N=ef,E_moment_on_CPE_Nm=em,
                local_gravity_force_N=ef-fsole,contact_moment_E_Nm=msole,traction_facet_fraction=facets,
                traction_circular_fraction=ratio,combined_facet_fraction=util.max()/np.cos(np.pi/32),
                wheel_loads_N=loads[:,1:],wheel_bands_normal_N=wheel_bands,wheel_drive_Nm=wtor,
                region=[q for a in region for q in a],points=points_rows,CoM_m=first/15,first_moment_kgm=first)

def check_res(q,foot=True):
    c=q["checks"]
    ok=(c["force_global_error_N"]<=1.e-5 and c["moment_global_error_Nm"]<=1.e-6
        and c["leg_map_error_Nm"]<=1.e-6 and c["ankle_map_error_Nm"]<=1.e-6
        and c["max_bound_violation"]<=1.e-7 and c["max_row_violation"]<=1.e-7 and c["max_eq_residual"]<=1.e-5
        and q["leg_peak_Nm"]<=CAP+1.e-7 and q["combined_facet_fraction"]<=1.+1.e-7
        and q["traction_facet_fraction"]<=1.+1.e-7 and max(abs(q["ankle_signed_Nm"][:,1]))<=16.+1.e-7)
    if foot:
        ok &= c["actual_pressure_peak_kPa"]<=80.+1.e-6 and min((v for v in q["CoP_edge_mm"] if v is not None),default=100.)>=5.-1.e-6
    else:
        ok &= min(q["wheel_loads_N"][:,1,2])>=10.-1.e-7 and max(abs(q["wheel_drive_Nm"]))<=4.+1.e-7
    return bool(ok)

def locked_loss(f,st):
    # Prospective truncation of the old uniform traction field upon material removal.
    old=ref_grid(f).reshape(2,CELLS,3)
    cells,area=CELLDATA["HPT_slot32"]
    retained=old*(area/AREA0)[None,:,None]
    lost=old-retained
    arm_full=np.stack([GRID@r.T+p-e for p,e,r in zip(st["stance"],st["E"],st["orientation"])])
    arm_cut=np.stack([cells@r.T+p-e for p,e,r in zip(st["stance"],st["E"],st["orientation"])])
    moment=np.cross(arm_full,old).sum(axis=1)-np.cross(arm_cut,retained).sum(axis=1)
    return dict(lost_force_world_N=lost.sum(axis=1),lost_ground_moment_about_E_Nm=moment,
      original_nonzero_cut_cells=(np.linalg.norm(old[:,area<AREA0-1.e-12],axis=2)>1.e-7).sum(axis=1),
      assumption="original cell-uniform traction frozen before clipping; no redistribution")

def raw_frame(f,ex,i):
    return dict(f,index=i,key=ex["frame_id"],exchange=ex)

def preflight():
    assert digest(TASK)=="f63e1906f4c021beed0b5fcb79bd5b7265b98f735a467a07265d7a82fddcb5d7"
    assert digest(TASK).upper() in SIGN.read_text(encoding="utf-8-sig")
    freeze=read(JM/"数学阶段验收与总账.json")
    assert "11184" in json.dumps(freeze)
    H=read(HANDOFF)
    assert H["model"]["hardware"]["id"]=="AA2" and H["model"]["geometry"]["id"]=="O7P7"
    tree={};calib={}
    prev=read(JM/"E_独立审计及临界区间.json")
    for side in "LR":
        ex=H["paths"][side]
        raw=read(JM/f"D_C-{side}-balanced-2_路径与节点.json")["proof"]["rows"]
        assert len(raw)==len(ex["selected"])==81
        tree[side]={i:raw_frame(q,ex["selected"][i],i) for i,q in enumerate(raw)}
        for f in ex["additional_checked_intervals"]:
            i=f["global_sample"]
            v=next(q["case"] for q in prev[side]["critical_interval_checks"] if q["index"]==i)
            tree[side][f"{i:03d}-mid"]=raw_frame(v,f,i)
        keys={"000","064","080"}
        for name in ("CoP_mm","continuous_motor_Nm","foot_Pitch_Nm","friction","pressure_kPa"):
            i=min(range(81),key=lambda idx:raw[idx]["margins"][name])
            keys.update(f"{g:03d}" for g in range(max(0,i-1),min(i+2,81)))
        keys.update(["028","066","072","079"])
        regular=[int(k) for k in sorted(keys) if k not in ("000","064")]
        calib[side]=regular+[k for k in tree[side] if isinstance(k,str)]
    pri=[tree["L"][0],tree["L"][64],tree["R"][64]]
    assert np.max(abs(ref_grid(tree["L"][0])-ref_grid(tree["R"][0])))<1.e-9
    assert np.allclose(tree["L"][0]["pose"],tree["R"][0]["pose"],atol=1.e-10)
    tail=[tree[side][i] for side in "LR" for i in calib[side]]
    assert 3*len(tail)+3<100
    pin=[TASK,SIGN,HANDOFF,GEO,MASS_FILE,Path(__file__),JM/"E_独立审计及临界区间.json",
         *[JM/f"D_C-{side}-balanced-2_路径与节点.json" for side in "LR"],
         HP/"HP_第一阶段三方审核机读.json", HP/"HP_原生定姿净距及交体.csv",HP/"HP_板体与近邻件全样点边界.csv",
         HP/"HP_水平姿态和接地覆盖.csv",HP/"HP_正逆切换证据与缺失.csv",
         HP/"数学第一阶段只读复核"/"HP_正逆覆盖与阻断.csv",
         jm.WHEEL,jm.e.BASE/"第六轮_OC_PE收尾扩展与足踝最低力矩"/"450毫米端点及收纳.jsonl",
         *[Path(m.__file__) for m in (jm,jm.p,jm.e,jm.rc,jm.rm,jm.n,jm.u,jm.s,D,jm.u.t.cw)]]
    plan=dict(session_time=stamp(),prior=PRIOR,budget=LIMIT,max_total=400,python=sys.version,
              numpy=np.__version__,scipy=scipy.__version__,inputs={str(p):digest(p) for p in pin},
              approved_text_sha256=digest(TASK),paired_order=[f["key"] for f in pri],groups=GROUPS,
              paired_secondary="minimum peak per frame and LP closest old cell force at peak+1e-6 kPa, same rules all 3 groups",
              load_control="E0 equal exact, exact one-foot support at zero and lift, before zero lock archive Fz splits on both feet; not new contact mode",
              C_order=[f["key"] for f in tail]+[WHEEL],C_method="one min peak solve per group/frame plus wheel min max leg torque",
              D_method="alternate HiGHS basis at the two 064 endpoints, plus algebraic independent checks for every result",
              tie_and_retry="16-second time limit per LP; only non-infeasible solver failures get one alternate basis retry (polish failure keeps peak witness); ledger written before invocation",
              frozen_constraints=dict(pressure_kPa=80,cop_mm=5,mu=.45,continuous_Nm=11.16,activeDeg=49,thetaHalfDeg=10,netPitchNm=16),
              margin_tolerances=u.VOLUMES,slot={"original_mass_kg":.18,"estimated_A_mass_kg":NEW_MASS,
              "archived_local_CG_m":n.FOOT_CG,"local_shift_m":MASS_DELTA,
              "estimated_A_CG_m":n.FOOT_CG+MASS_DELTA,"CAD_absolute_proxy_positions_do_not_replace_math":True,
              "mass_return_total_kg":2*(.18-NEW_MASS),"body_cg_local_m":rm.CG})
    if not (OUT/"执行前登记与输入指纹.json").exists():
        save("执行前登记与输入指纹.json",plan)
    else:
        old=read(OUT/"执行前登记与输入指纹.json")
        # Source bytes and plan, not the generated timestamp, determine repeatability.
        assert {k:v for k,v in old["inputs"].items() if Path(k)!=Path(__file__)}=={
            k:v for k,v in plan["inputs"].items() if Path(k)!=Path(__file__)}
        assert old["C_order"]==plan["C_order"]
    return H,pri,tail

def wheel_state(cfg,bd,H):
    case=next(q for q in H["wheel"] if q["frame_id"]==WHEEL)
    cw=jm.u.t.cw
    des,sc,_,law,nt=bd
    origin=next(a for a in n.readl(jm.e.BASE/"第六轮_OC_PE收尾扩展与足踝最低力矩"/"450毫米端点及收纳.jsonl")
                  if a["id"]=="O7P7" and a["grade"]==0)
    chosen=next(x["s"] for x in cw.flat_geometry_roots(des,sc,law,nt) if x["root"]==origin["root"])
    st=cw.reconstruct_state(chosen,des,origin["tested_deg"])
    actual=jm.rigid(st)
    for side in "LR":
        for key in ("footplate","CPE"):
            for field in ("R_world_from_local","origin_world_m"):
                assert np.max(abs(np.asarray(actual[side][key][field])-case["actual"][side][key][field]))<1.e-7
        for k in ("E","W","A"):
            assert np.max(abs(actual[side]["joints_world_m"][k]-case["actual"][side]["joints_world_m"][k]))<1.e-7
    assert abs(st["wheel_gaps"]).max()<u.VOLUMES["position_m"]
    assert abs(st["motor_deg"]).max()<=49. and abs(st["theta_deg"]-90.).max()<=10.
    assert abs(np.rad2deg(st["angles"])-case["local_ankle_deg"]).max()<1.e-6
    return st,case

def wheel_fit(log,pack,group,st,case,bd,spec):
    s1,hw=(augmented if group=="slot_mass" else old_local_state)(st,spec)
    mat=n.build(s1,bd[0],("WA","WA"),bd[3],reference="local_CPE",mass=15.,method="body_only",cap=CAP,
                targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
    assert mat is not None
    q=n.gravity_axis(s1,.18)+hw["extra_ankle_gravity_projection_Nm"]
    g=mat["gravity"]+hw["extra_power_Jacobian_Nm"]
    a=8*mat["point_count"]
    b=mat["u"].copy()
    b[a:a+16]=np.r_[-g,g]
    mat.update(gravity=g,u=b,q=q.ravel(),qF=np.zeros((6,len(mat["obj"]))))
    hr=rm.law(s1,spec)
    assert min(hr["foot_mode_travel_deg"].ravel())>=-1.e-7
    res=log.lp(pack,f"{WHEEL}/{group}/wheel_min_peak_leg",mat)
    if not res.success:
        return dict(group=group,accepted=False,status=res.status,message=res.message)
    q0=direct(st,mat,None,res.x,hw,group,False)
    archived=case["ref"]["wheel_leg_data"]
    q0.update(group=group,accepted=check_res(q0,False),epigraph_Nm=res.x[-1],active_margin_deg=49-abs(st["motor_deg"]).max(),
              theta_margin_deg=10-abs(st["theta_deg"]-90).max(),ankle_travel_min_deg=min(hr["foot_mode_travel_deg"].ravel()),
              normal_force_target_margin_N=min(q0["wheel_loads_N"][:,1,2])-10,
              ankle_local_deg=case["local_ankle_deg"],plate_ground_mm=case["ref"]["plate_ground_gap_mm"],
              wheels_ground_mm=st["wheel_gaps"]*1000,
              archived_delta={"leg_Nm":np.asarray(q0["leg_net_Nm"])-archived["torques_Nm"],
                              "wheels_N":q0["wheel_loads_N"]-np.asarray(archived["forces_N"])[:,1:]},
              mass_delta=hw.get("slab_delta"),remaining_chassis_kg=hw["remaining_after_kg"],
              contact_points_m=[p[3] for p in mat["points"]],point_forces_N=res.x[:-1].reshape(-1,3),
              point_mapping=[p[:3] for p in mat["points"]],pressure_CoP="不适用，两足离地",
              F1="四轮几何接地，板外禁碰存在；原板另有板轮交体")
    return q0

def baseline(f,cfg,bd,spec):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    if issue:=geometry_check(st,f):
        return dict(accepted=False,issue=issue)
    mat,ids,hw,h,s0,des=pressure_model(st,f,"original",bd,spec)
    x=np.r_[ref_grid(f)[ids].ravel(),CAP]
    metrics=rc.metrics(s0,mat,ids,x,hw,h,spec,f["side"],f["zero"],review=True)
    reference_error={k:float(abs(np.asarray(metrics[k])-f[k]).max()) for k in
            ("foot_load_N","net_legs_Nm","ideal_on_foot_axis_Roll_Pitch_Yaw_Nm","peak_pressure_kPa")}
    if metrics["accepted"] and max(reference_error.values())<=1.e-6:
        q=direct(st,mat,ids,x,hw,"original",True)
        assert check_res(q)
        return dict(accepted=True,reference_error=reference_error,original_foot_load_N=metrics["foot_load_N"],
                    leg=metrics["peak_Nm"],peak_kPa=metrics["peak_pressure_kPa"],checks=q["checks"],
                    expected_fz=des)
    return dict(accepted=False,reference_error=reference_error,metrics_error=metrics["errors"],issue=metrics["issue"])

def execute_A():
    log=Budget()
    H,pri,tail=preflight()
    cfg,bd=u.setup();spec=jm.e.spec()
    assert json.dumps(spec,sort_keys=True)==json.dumps(H["model"]["hardware"],sort_keys=True)
    proof={}
    for f in pri:
        q=baseline(f,cfg,bd,spec)
        proof[f["key"]]=q
        print(f["key"],q,flush=True)
    st,case=wheel_state(cfg,bd,H)
    wheel=wheel_fit(log,"A","original",st,case,bd,spec)
    print("wheel",wheel["accepted"],wheel.get("archived_delta"),flush=True)
    save("A_原板及冻结构型回归.json",dict(foot=proof,wheel=wheel,
      wheel_reference_peak_error_Nm=abs(wheel["leg_peak_Nm"]-case["ref"]["wheel_leg_data"]["peak_Nm"]) if wheel["accepted"] else None))
    assert all(r["accepted"] for r in proof.values()) and wheel["accepted"]


def case_directory():
    p=OUT/"逐帧见证"
    p.mkdir(exist_ok=True)
    return p

def case_file(pack,key):
    return case_directory()/(pack+"_"+key.replace("/","_")+".json")

def native_status():
    src=csv_in(HP/"HP_原生定姿净距及交体.csv")
    selected=[dict(frame_id=x["frame_id"],physical_leg=x["leg"],profile=x["profile"],a=x["a"],b=x["b"],
                   volume_mm3=float(x["volume_mm3"]),source="第一阶段原生定姿")
              for x in src if x["classification"]=="non-fixed clearance pair" and float(x["volume_mm3"])>0]
    prior=BASE/"第六轮_O7P7-AA2中间架与收纳_SolidWorks复核"/"数学联合只读复核"/"受影响数学帧与派生姿态清单.csv"
    selected.extend(dict(frame_id=v["frame_id"],physical_leg=v["physical_leg"],profile="F1共享板外件",a="carrier",b="CPE",
              volume_mm3=float(v["carrier_cpe_residual_mm3"]),source="前项 F1 同帧内核布尔")
              for v in csv_in(prior) if v["gate"]=="F" and v["candidate"]=="F1" and v["body_concept"]=="reduced"
              and v["carrier_cpe_residual_mm3"] and float(v["carrier_cpe_residual_mm3"])>0)
    return selected

def solve_frame(log,pack,f,cfg,bd,spec,obstructions,method="highs-ipm",polish=False):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    ex=f["exchange"]
    out=dict(frame_id=f["key"],path_id=f["path_id"],stage=f["stage"],
            contact_mode=ex["contact_mode"],support_leg=f["side"] if f["zero"] else "L/R",
            mathematical_model="O7P7-AA2-JM-v1.0",lift_m=f["lift_m"],frozen_body_m_rad=f["pose"],
            frozen_active_deg=ex["active_relative_deg"],frozen_theta_phi_deg=ex["theta_phi_deg"],
            frozen_local_ankle_deg=ex["paired_ankle_local_deg"],
            F1_observed_blocks=[v for v in obstructions if v["frame_id"]==f["key"]],
            geometry_issue=geometry_check(st,f),groups={})
    if out["geometry_issue"]:
        return out
    out["locked_loss"]=locked_loss(f,st)
    out["source_fz_N"]=np.asarray(f["foot_load_N"])[:,2]
    out["source_peak_pressure_kPa"]=f["peak_pressure_kPa"]
    for group in GROUPS:
        mat,ids,hw,h,s0,desired=pressure_model(st,f,group,bd,spec)
        grid=CELLDATA["sole_frozen" if group=="original" else "HPT_slot32"]
        x,trace=basis(pack,f["key"],group,mat,ids,grid,ref_grid(f),log,method,polish)
        if x is None:
            out["groups"][group]=dict(accepted=False,trace=trace,Fz_target_N=desired,
                geometry_or_load="fixed pose, fixed normal shares, full coupled load constraints")
            continue
        state=rc.metrics(s0,mat,ids,x,hw,h,spec,f["side"],f["zero"],review=True)
        q=direct(st,mat,ids,x,hw,group,True)
        if np.max(abs(q["ankle_signed_Nm"]-state["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]))>1.e-6:
            raise ValueError("signed ankle force mismatch")
        assert np.max(abs(np.asarray(q["leg_net_Nm"])-state["net_legs_Nm"]))<1.e-6
        assert np.max(abs(q["E_force_on_CPE_N"]-state["installed_total_force_about_E_N"]))<1.e-6
        assert np.max(abs(q["E_moment_on_CPE_Nm"]-state["installed_total_moment_about_E_Nm"]))<1.e-6
        for j,p in enumerate(state["CoP_world_m"]):
            if p is None:
                assert q["CoP_world_m"][j] is None
            else:
                assert np.max(abs(np.asarray(p)-q["CoP_world_m"][j]))<1.e-8
        q.update(accepted=bool(state["accepted"] and check_res(q)),trace=trace,Fz_target_N=desired,
            leg_axis_order=state["motor_axis_names"],critical_leg_axis=state["critical_axis"],
            active_margin_deg=49-abs(st["motor_deg"]).max(),theta_margin_deg=10-abs(st["theta_deg"]-90).max(),
            ankle_travel_min_deg=float(min(h["foot_mode_travel_deg"].ravel())),
            ankles_motor_static_proxy_Nm=state["motor_side_static_Nm"],balance_residual_Nm=state["signed_balance_residual_Nm"],
            original_formula_checks=state["errors"],ankle_CPE_reaction_Nm=-q["ankle_signed_Nm"],
            mass_delta=hw.get("slab_delta"),remaining_chassis_kg=hw["remaining_after_kg"])
        out["groups"][group]=q
    return out

def execute_foot(pack):
    log=Budget()
    assert (OUT/"A_原板及冻结构型回归.json").exists()
    A=read(OUT/"A_原板及冻结构型回归.json")
    assert all(v["accepted"] for v in A["foot"].values()) and A["wheel"]["accepted"]
    assert A["wheel_reference_peak_error_Nm"]<1.e-6
    H,pri,tail=preflight()
    cfg,bd=u.setup(); spec=jm.e.spec()
    items={"B":pri,"C":tail,"D":pri[1:]}[pack]
    block=native_status()
    for f in items:
        p=case_file(pack,f["key"])
        if p.exists():
            continue
        out=solve_frame(log,pack,f,cfg,bd,spec,block,method="highs-ds" if pack=="D" else "highs-ipm",polish=pack=="B")
        n.dump(p,out)
        print(pack,f["key"],out["geometry_issue"],{k:(v["accepted"],v["trace"].get("minimum_peak_kPa")) for k,v in out["groups"].items()},flush=True)
    if pack=="C":
        target=case_file("C",WHEEL)
        if not target.exists():
            st,case=wheel_state(cfg,bd,H)
            base=A["wheel"]
            pieces=[base]+[wheel_fit(log,"C",group,st,case,bd,spec) for group in GROUPS[1:]]
            save(target.relative_to(OUT),dict(frame_id=WHEEL,path_id=WHEEL.rsplit("/",1)[0],
                model="O7P7-AA2-JM-v1.0",F1_observed_blocks=[v for v in block if v["frame_id"]==WHEEL],
                archived_no_load_on_feet=True,groups={g["group"]:g for g in pieces}))
            print("C/wheel",[(g["group"],g["accepted"]) for g in pieces],flush=True)

