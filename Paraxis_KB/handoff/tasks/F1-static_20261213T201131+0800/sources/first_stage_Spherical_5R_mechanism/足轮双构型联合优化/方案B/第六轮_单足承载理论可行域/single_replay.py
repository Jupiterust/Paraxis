"""Verify E0, archived B2/C2 diagnostics and power transfer by finite differences."""
import argparse
from single_core import *


def fd_balance(s, data, method="body_only", total=15.):
    design=s["design"]
    q=s["st"]["q"]
    hip=s["st"]["hip"]
    body_R=s["st"]["gg"]["world_R"][0]
    F0=n.chart_of(s)["rot"]
    cell=data["pressure_and_traction_certificate"]
    f=np.asarray([x["force_N"] for x in cell])
    points=np.asarray([x["point_m"] for x in cell])
    side=np.asarray([x["side"] for x in cell],dtype=int)
    foot_cg=np.asarray(data["foot_CG_world_m"])
    f_g=np.asarray(data["foot_gravity_N"])
    factor=total/15. if method=="uniform" else 1.
    E=s["E"]

    def energy_coordinates(qq):
        local,norm,regular=m.m.leg_geometry(design,qq)
        assert regular.all()
        xyz=local@body_R.T+hip[:,None,:]
        vx=(xyz[:,3]-xyz[:,0])/design.lengths[2]
        vy=-norm@body_R.T
        rot=np.stack((vx,vy,np.cross(vx,vy)),axis=-1)@F0.transpose(0,2,1)
        newE=xyz[:,3]
        verts=newE[side]+np.einsum("kij,kj->ki",rot[side],points-E[side])
        cg_foot=newE+np.einsum("kij,kj->ki",rot,foot_cg-E)
        pts,weights=m.m.link_mass_points(design,xyz,hip)
        Other=pts[:,:,2].copy()
        Other[:,4]=0. # foot gravity gets its own real COG below
        return np.array([np.sum(verts*f),-G*factor*np.sum(weights*Other),np.sum(cg_foot*f_g)])

    eps=1.e-6
    calc=[]
    spherical_fd=[]
    for i in range(8):
        j,k=divmod(i,4)
        dq=np.zeros((2,4))
        dq[j]=s["st"]["dec"][j].T[:,k]*eps
        q1=q+dq.reshape((2,2,2))
        q0=q-dq.reshape((2,2,2))
        calc.append(-(energy_coordinates(q1)-energy_coordinates(q0))/(2.*eps))
        spherical_fd.append((m.m.spherical(q1,design)[0].ravel()-m.m.spherical(q0,design)[0].ravel())/(2.*eps))
    terms=np.asarray(calc)
    fd=terms.sum(axis=1)
    return dict(steps_rad=eps,net_fd_Nm=fd,fd_terms_columns=["ground","legs_without_sole","sole"],
                terms_fd_Nm=terms,fd_minus_analytic_Nm=fd-np.asarray(data["torques_Nm"]),
                max_virtual_work_difference_Nm=float(max(abs(fd-np.asarray(data["torques_Nm"])))),
                spherical_virtual_motor_identity_max=float(abs(np.asarray(spherical_fd)-np.eye(8)).max()))


def old_replay(l,law,neutral):
    des,sc,feet=case(IDS[0])
    b,c,_,_=archived()
    fitted={r["name"]:r for r in n.read_json(PREVIOUS/"六概念固定筛选.json")}
    out=[]
    for name,x in (("B2_OC",b),("C2_OC",c)):
        v=top.BYNAME[name]
        p=np.asarray(fitted[name]["mechanical_parameters"])
        home=np.asarray(fitted[name]["distance_reference_m"])
        st=pose(des,sc,feet,x,law,neutral)
        base,s,md=top.pressure_system(st,des,v,law,("E","E"))
        bound,Q,R,parts,active=top.bind_ankle(base,s,v,p,home)
        c=bound["force"][0,0,2].copy(); c[-1]=1e-5
        a=l.lp(name+"/historic_physical",bound,c)
        a2=l.lp(name+"/historic_ideal_with_OC_mass_reaction",dict(bound,ub=bound["ub"][:-8],u=bound["u"][:-8]),c)
        met=n.metrics(bound,a); met2=n.metrics(bound,a2)
        out.append(dict(concept=name,geometry=n.frame_data(st),new_hardware_mass=md,
                        fitted_parameters=p,actuator_remote_OC_terms_Nm=R,ideal_shoe_torque_reference=Q,
                        reference_line_details=parts,original_physical=met,original_ablation=met2))
    return out


def run():
    ledger=Ledger("replay","E0与原模型")
    data=[]
    with n.free_roll_model():
        law,neutral=d.setup()
        for name in IDS:
            des,sc,feet=case(name)
            p=frame(ledger,name+"/E0",des,sc,feet,E0,law,neutral,certificate=True,
                    normal_bounds=((0,5.,147.15),(1,5.,147.15)))
            p.update(case_id=name)
            if p["accepted"]:
                assert max(abs(np.array(p["geometry"]["theta_phi_deg"])[...,0].ravel()-90.))<1e-8
                ans=fd_balance(pose(des,sc,feet,E0,law,neutral),p)
                p["virtual_work"]=ans
            data.append(p)
        old=old_replay(ledger,law,neutral)
    write("输入回归与E0验收.json",dict(standing=data,prior_concept_replays=old,
                                        note="older real-concept results retain original mass and reaction force path"))
    print([(x["case_id"],x["status"],x.get("peak_Nm"),
             x.get("virtual_work",{}).get("max_virtual_work_difference_Nm")) for x in data],flush=True)
    print([(x["concept"],x["original_physical"].get("forces_N"),x["original_ablation"].get("forces_N")) for x in old],flush=True)


if __name__=="__main__":
    run()

