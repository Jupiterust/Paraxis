"""Check virtual-work derivatives and collect mechanical witness rows from the archived native CAD."""
from ank_common import *


def reference_value(st,ds,sc,laws,q):
    v=st["st"]
    R=v["gg"]["world_R"][0]
    vv=m.world_state(ds,sc,q,v["hip"].mean(0),R)
    return m.foot.reference(chart_of(dict(st=vv,body=st["body"])),laws)[0]


def virtual_work():
    laws,neutral=d.setup()
    data=[]
    for name in CASES:
        for top in TOPO:
            case=book()[name]
            for i in (0,8,16):
                ds,sc,feet,st=known_pose(select_archive()[name,top][1][i],case,top,laws,neutral)
                v=st["st"]
                q=v["q"]
                values,jac=m.foot.reference(chart_of(st),laws)
                checked=np.empty_like(jac)
                for j in range(2):
                    for k in range(4):
                        move=np.zeros_like(q)
                        move[j,k//2,k%2]=1.e-6
                        u=reference_value(st,ds,sc,laws,q+move)
                        w=reference_value(st,ds,sc,laws,q-move)
                        checked[j,k]=(u[j]-w[j])/2e-6
                decoded=np.array([v["dec"][j]@(-jac[j]) for j in range(2)])
                data.append(dict(case=name,topology=top,frame=i,nominal_reference_deg=np.rad2deg(values),
                    analytic=jac,finite_difference=checked,max_difference=float(abs(jac-checked).max()),
                    reaction_per_Nm_8motors=decoded.ravel(),
                    retarget_note="Reference endpoint differential fixed body pose. OC/CE mapping is conditional on the archived math law."))
    tab("虚功参考端差分校验.csv",data)
    print("max VW derivative difference",max(x["max_difference"] for x in data),flush=True)


def geometry():
    picks=[]
    for x in read_csv(CAD/"E5_逐对净距最近点与交体.csv"):
        try: step=int(x["step"])
        except ValueError: continue
        if step not in [100,213,233,254,255,264,296,337,356,377,393]:continue
        picks.append(dict(x,source="native N0372, E5 exchange only",scope="archived geometry variant; independent C021 clearance unknown"))
    tab("历史原生同帧件对与净距.csv",picks)
    gap=[]
    for q in readl(HERE/"切换候选逐事件.jsonl"):
        if "centers_C_D_P_E_W_A_m" not in q:continue
        gap.append(dict(case=q["case"],topology=q["topology"],event=q["event"],
                        theta_phi_deg=q["theta_phi_deg"],wheel_floor_mm=q["W_A_floor_mm"],
                        sole_fixture_gap_mm=q["foot_lowest_mm"], cross_leg_joint_center_proxy_mm=q["cross_leg_min_joint_center_mm"],
                        ankle_axes_world=q["ankle_axes_world"],ankle_origins_m=q["ankle_origins_m"],
                        intended_pairs="foot and W/A, reference linkage and CPE, DP and CPE, G2 and frame, cross-leg",
                        approach_interval="unconnected", reverse_interval="unconnected",evidence="analytical points and normals only"))
    tab("候选零载与切换扫掠索引.csv",gap)


if __name__=="__main__":
    with free_roll_model():
        virtual_work()
    geometry()