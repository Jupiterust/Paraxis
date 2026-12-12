"""Differentials of the signed horizontal-sole planar chart at the archived state."""
import math
import numpy as np
from mpmath import iv
from scipy.spatial.transform import Rotation
from audit import *
iv.dps=55
UP=np.array([0.,0.,1.]); EX=np.array([1.,0.,0.]); EY=np.array([0.,1.,0.])
RAW_SCALE=np.r_[[.1]*3,[1.]*21]
GEO_PAD=1e-9
RATE_PAD=5e-7
MARGIN_PAD=.000002
DEG=np.pi/180.

def interval(x,pad=GEO_PAD):
    return iv.mpf(float(x))+iv.mpf([-pad,pad])
def outer(i):
    return [np.nextafter(float(i.a),-np.inf),np.nextafter(float(i.b),np.inf)]
def coords(a):return {k:arr(x) for k,x in a.items()}
def skew_y(t):return Rotation.from_rotvec(EY*t)
def rate_coeff(geometry,k):
    P=[coords(p) for p in geometry]
    c=[]
    for p in P:
        r=p["C"]-p["O"]; V=p["E"]-p["C"]
        c.append(dict(k=r[2]/r[0],V=V,f=1000*(V[2]-r[2]/r[0]*k["w"]*V[0]),A=1000*(1-k["w"])*V[0]))
    return c

def margins_at(b,card):
    body=arr(b["body"])
    ref=arr(card["Q_pose_reference"])
    so=arr(b["foot"]);rso=arr(card["Q_sole_ref"])
    off=1000*(body-ref)[[0,1,5]]
    ez=1000*(so-rso)
    BR=20.-off[0];L=20.+ez[0,0];R=20.-ez[1,0]
    assert maxabs(off-b["ref_offsets"]["body_mm"])<1e-11
    assert maxabs(ez-b["ref_offsets"]["foot_XYZ_mm"])<1e-11
    return dict(ref_body=ref,ref_feet=rso,body_world=body,feet_world_m=so,e_body_mm=off,e_feet_mm=ez,
                m_B_mm=BR,m_L_mm=L,m_R_mm=R,S_mm=BR+L,original_S_formula_mm=40+ez[0,0]-off[0])

def q_check(card,q,k,X,R):
    # Q records store the CPE frame, the ankle point, and wheel hubs. In the
    # signed lower link W=C+w(E-C), so C follows by a direct affine identity.
    q_pts=[]
    for i in range(2):
        E=arr(q["foot"][i]);W=arr(q["wheels"][2*i]["center"])
        C=(W-k["w"]*E)/(1-k["w"])
        O=arr(q["body"])[[0,1,5]]+(i-.5)*k["track"]*EY
        q_pts.append(dict(C=C,E=E,O=O))
    l,r=rate_coeff(q_pts,k)
    J=arr([[0,0,-l["A"]],[0,r["k"]-l["k"],-l["f"]],[1,(l["k"]+r["k"])/2,l["f"]/2]])
    back=arr(card["Jacobian_g_d_mean"])
    assert maxabs(J-back)<1e-9 and abs(J[1,1])>1e-2 and abs(J[2,0]-1)<1e-10
    Rv=arr(card["directions"]["R"]["v"]); Xv=Rv*[.5,1.,1.]
    pz=((J@Rv)[1]/2-.04*J[1,2])/J[1,1]
    pv=arr([-(J[2,1]*pz+.04*J[2,2])/J[2,0],pz,.04])
    assert J[1,1]>0 and abs((J@pv)[1]-(J@Rv)[1]/2)<1e-10 and abs((J@pv)[2])<1e-10
    data=[]
    for name,v in zip("RXP",[Rv,Xv,pv]):
        d=card["directions"][name]
        assert maxabs(v-d["v"])<1e-9
        a,b,m=J@v
        a,b=-a,-b
        Xlr=arr([m+b/2,m-b/2])
        ratio=v[0]/a
        assert d["X_per_g_bound"][0]<ratio<d["X_per_g_bound"][1]
        data.append(dict(point=card["Q"],route=name,v=v,units=["mm","mm","rad"],g_down_mm=a,d_decrease_mm=b,mean_X_mm=m,
          foot_X_direction_mm=Xlr,foot_signed_X_window_cost_per_g=[-Xlr[0]/a,Xlr[1]/a],
          forward_X_mm=v[0],X_per_g=ratio,X_per_g_bound=d["X_per_g_bound"],D_per_g=b/a,
          limiting_linear_row=d["predicted_edges"][0],predicted_window_records=d["margins"],
          occurred_finite="未试" if name=="P" else "R／X 既有两点通过",
          selection="两个槽位中 X 的保守上界低于 P 的下界" if name=="P" else ("基准槽" if name=="R" else "挑战槽")))
    rr,xx,pp=data
    den=card["P_z_denominator_bound"]
    assert den[0]>0 and den[0]<J[1,1]<den[1]
    assert xx["X_per_g_bound"][1]<pp["X_per_g_bound"][0]<rr["X_per_g_bound"][0]
    ends=[margins_at(v,card) for v in (R,X)]
    for v in ends:assert abs(v["S_mm"]-v["original_S_formula_mm"])<1e-12 and abs(v["S_mm"]-4.457523)<1e-6
    dh=ends[1]["m_B_mm"]-ends[0]["m_B_mm"]
    assert abs(ends[1]["S_mm"]-ends[0]["S_mm"])<1e-10 and abs(dh+ends[1]["m_L_mm"]-ends[0]["m_L_mm"])<1e-10
    table("A_Q方向及P排程.csv",[{k:v for k,v in x.items() if k!="predicted_window_records"} for x in data])
    return dict(Q_J_g_d_mean=J,Q_recovered=data,P_denominator_interval=den,
                endpoint_window=dict(R_End=ends[0],X_End=ends[1]),X_minus_R_signed_m_B_m_L_mm=[dh,-dh],
                translation_identity=dict(g=0,d=0,m_B=-1,m_L=1,S=0),rounding=dict(actual_sum=ends[0]["S_mm"],sum_rounded_to_6=round(ends[0]["S_mm"],6),sum_of_rounded_components=round(ends[0]["m_B_mm"],6)+round(ends[0]["m_L_mm"],6),signed_display_difference_mm=ends[0]["S_mm"]-4.457523))

def angle_inputs(p,k):
    u=(p["E"]-p["C"])/k["CE"]
    return math.atan2(-u[2],u[0])

def n16_maps(p,side,b,k,spec):
    i=int(side=="R")
    def raw(x):return arr(json.loads(spec[x]))
    axis=raw("crank_axes_math"); sense=raw("theta_to_physical_sign")
    O=raw("drive_station_midpoints_m")
    e=raw("output_crank_eye_E0_m")-O
    a0=arr(b["cranks"])[2*i:2*i+2]*DEG*sense
    crank=O+np.cos(a0)[:,None]*e+np.sin(a0)[:,None]*np.cross(axis,e)
    pitch=angle_inputs(p,k)-k["chart_neutral_pitch_rad"][i]
    R=skew_y(pitch).as_matrix()
    eyes0=np.array([[0,.03*(1-2*i),-.03],[0,-.03*(1-2*i),-.03]])
    eyes=eyes0@R
    N=(eyes-crank)/(raw("L_eye_mm")*.001)[:,None]
    spread=np.cross(axis,crank-O)
    coef_B=np.einsum("ij,ij->i",N,spread)
    D=np.stack((np.cross(-EY,eyes),np.cross(-(1-2*i)*R.T@EX,(eyes0-.014*UP)@R)),axis=-1)
    A=np.einsum("ij,ijk->ik",N,D); low=np.linalg.svd(A,compute_uv=False)[-1]
    t_beta=A[:,0]/coef_B
    assert maxabs(np.linalg.norm(sh:=eyes-crank,axis=1)-raw("L_eye_mm")*.001)<1e-12
    assert np.array_equal(np.sign(coef_B),raw("E0_branch"))
    archive=b["space"][i]["resolution"]
    assert abs(min(abs(coef_B))-archive["min_B"])<1e-12 and abs(low-archive["min_A"])<1e-12
    return dict(R=R,theta_rad=a0,axis=axis,axis_sign=sense,O=O,crank=crank,eyes=eyes,N=N,spread=spread,A=A,B=coef_B,
                sigma=low,t_beta=t_beta,pitch=pitch,F=raw("fixed_F_comp_m"),D=D)

def leg_matrix(p,k,i):
    a=p["C"]-p["O"]; d=p["D"]-p["O"];u=p["P"]-p["D"];v=p["E"]-p["C"]
    split=k["CP"]/k["CE"]
    # Unknown [C_x', C_z', D_x', D_z']; input [body X', body Z', beta'].
    M=np.array([[0.,1.,0.,0.],[a[0],a[2],0.,0.],[0.,0.,d[0],d[2]],[-u[0],-u[2],u[0],u[2]]])
    Ub=np.array([[0.,0.,(1-i)*k["w"]*v[0]],[a[0]/1000,a[2]/1000,0.],
          [d[0]/1000,d[2]/1000,0.],[0.,0.,(1-i)*split*(u@np.cross(EY,v))]])
    H=np.linalg.inv(M)@Ub
    sx=interval(a[0],2*GEO_PAD)
    ddx,ddz=(interval(d[j],2*GEO_PAD) for j in (0,2))
    ux,uz=(interval(u[j],2*GEO_PAD) for j in (0,2))
    det=ddx*uz-ddz*ux
    assert min(abs(x) for x in outer(det))>1e-3 and max(outer(sx))<-.1
    Rscale=np.array([.1,.1,.1,.1])
    S=M*.1/Rscale[:,None]
    sigma=np.linalg.svd(S,compute_uv=False)[-1]
    assert sigma-2e-8>0
    return M,Ub,H,dict(sigma=sigma,lower=sigma-2e-8,element_uncertainty_m=2*GEO_PAD,
                       C_signed_X_m=outer(sx),D_2_by_2_determinant_m2=outer(det),row_scale=Rscale,
                       residual=maxabs(M@H-Ub))

def maps(X,k,spec,profile):
    result=[];joints=[]
    h=np.eye(3);input_xyz=np.array([[.001,0,0],[0,0,0],[0,.001,0]])
    raw=np.zeros((24,3));raw[:3]=input_xyz
    for i,s in enumerate("LR"):
        P=coords(X["position_reconstructed"][i])
        coef=rate_coeff([P],k)[0]
        BETA=(1-i)*h[2]
        V=P["E"]-P["C"]
        V_beta=np.outer(np.cross(EY,V),BETA)
        M,ub,H,piv=leg_matrix(P,k,i)
        # Independent chart derivative: recover C from main rim height
        # and the negative distance circle, compare with the full block.
        dz=k["w"]*V[0]*BETA
        dx=input_xyz[0]+coef["k"]*(input_xyz[2]-dz)
        assert maxabs(np.vstack((dx,dz))-H[:2])<1e-12
        C=np.vstack([H[0],np.zeros(3),H[1]])
        D=np.vstack([H[2],np.zeros(3),H[3]])
        E=C+V_beta
        W=C+k["w"]*V_beta
        A=C+(k["aux"][0]*V_beta+np.cross(-EY,V_beta.T).T*k["aux"][1])/k["CE"]
        PP=C+k["CP"]/k["CE"]*V_beta
        phi=[]
        for which,J,label in ((P["C"],C,"OC"),(P["D"],D,"OD")):
            rr=which-P["O"]
            JJ=J-input_xyz
            ph=(-rr[2]*JJ[0]+rr[0]*JJ[2])/k[label]**2
            phi.append(ph)
        raw[6+4*i]=phi[0];raw[8+4*i]=phi[1];raw[15+3*i]=BETA
        beta_host=np.outer(EY,BETA)
        directions={}
        material={}
        for j,(tag,F) in enumerate((("WM",W),("WA",A))):
            idx=2*i+j
            w=X["wheels"][idx];axis=arr(w["axis"])
            assert maxabs(axis+EY)<1e-12
            rotor=(np.cross(axis,UP)@F)/w["radius"]-axis@beta_host if idx in ACTIVE_WHEELS else None
            if rotor is not None:raw[20+idx]=rotor
            materials=[]
            for p in w["contact_xyz_m"]:
                r=arr(p)-w["center"]
                rate=F+np.cross(beta_host.T,r).T
                if rotor is not None:rate+=np.outer(np.cross(axis,r),rotor)
                projections=arr([UP,w["longitudinal"],w["lateral"]])@rate
                if rotor is not None: assert maxabs(projections)<1e-12
                materials.append(dict(world_xyz_m=p,material_velocity_matrix=rate,normal_roll_lateral_matrix=projections))
            directions[w["wheel"]]=dict(axis=axis,spin_rate_matrix_rad=rotor,materials=materials,
               phase= X["phase"][w["wheel"]],mode="接地材料速度为零" if rotor is not None else "悬空，转子相位自由")
        polynomial=profile[s]["geometry"]["coordinates"][0][:-1]
        material_h=profile[s]["properties"]["z_contact_mm"]
        assert len(polynomial)==8 and material_h==-50
        pts=np.c_[arr(polynomial)*.001,np.full(8,-.05)]+P["E"]
        assert maxabs(pts[:,2]-X["foot_gaps_mm"][i]*.001)<1e-12
        nm=n16_maps(P,s,X,k,spec[s])
        tv=np.outer(nm["t_beta"],BETA)
        assert maxabs(nm["B"][:,None]*tv-np.outer(nm["A"][:,0],BETA))<1e-12
        o_maps=[];eye_maps=[];crank_eye_maps=[]
        for j in range(2):
            o_maps.append(E+np.outer(np.cross(EY,nm["R"]@nm["O"][j]),BETA))
            crank_eye_maps.append(E+np.outer(np.cross(EY,nm["R"]@nm["crank"][j]),BETA)
                                   +np.outer(nm["R"]@nm["spread"][j],tv[j]))
            eye_maps.append(E.copy())
        cpe_F=E+np.outer(np.cross(EY,nm["R"]@nm["F"]),BETA)
        # At Roll=0, Pitch axis, E pin, foot origin coincide. The Roll
        # offset is a constant 14 mm in the sole frame; both translate by E'.
        pins=dict(pitch_E=E,roll_14mm_on_sole=E,yaw=E,foot_bottom_vertices=[E.copy() for _ in polynomial],
                  crank_axis_centers=o_maps,crank_rod_centers=crank_eye_maps,foot_eye_centers=eye_maps,CPE_mount_F=cpe_F)
        joints+= [np.rad2deg(phi[0]),np.rad2deg(phi[0]),np.rad2deg(phi[1]),np.rad2deg(phi[1])]
        result.append(dict(side=s,points=dict(O=input_xyz,C=C,D=D,P=PP,E=E,W=W,A=A),pose=P,
            body_world_omega=np.zeros((3,3)),sole_world_omega=np.zeros((3,3)),CPE_world_omega=beta_host,
            pressure_material_world_m=pts,pins_and_foot_material=pins,upper_relative_phi_theta=np.vstack((phi[0],np.zeros(3),phi[1],np.zeros(3))),
            wheel=directions,n16=nm,n16_signed_rate_deg=np.rad2deg(nm["axis_sign"][:,None]*tv),leg_closure_A_eq=M,leg_closure_B_input=ub,
            leg_reconstructed_H=H,pivots=piv))
    J=np.vstack((joints,result[0]["n16_signed_rate_deg"],result[1]["n16_signed_rate_deg"]))
    world=np.vstack([r["points"]["E"]*1000 for r in result])
    gap=world[2]; delta=world[3]-world[0]
    eta_s=world[0]-h[0]
    I=np.stack((raw[0]*1000,raw[2]*1000,result[0]["CPE_world_omega"][1]))
    assert maxabs(I-np.eye(3))<1e-12
    assert maxabs(raw[3:6])==0 and maxabs(world[[1,4]])==0
    right=coords(X["position_reconstructed"][1])
    pivot=(right["A"]-right["W"])[0]
    assert abs(pivot)>.25
    return dict(legs=result,angular_and_position_recovery=I,sigma_lower=1.-1e-12,
        full_24=raw,full_24_scale=RAW_SCALE,full_24_rank_in_family=3,
        rank_shape_after_common_X_quotient=2,
        full_axis_rates_deg=J,foot_xyz_mm_rate=world,ground_gap_mm_rate=gap,relative_d_mm_rate=delta,
        S_rate_mm=eta_s,right_beta_contact_pivot_m=pivot,right_beta_contact_pivot_abs_lower_m=abs(pivot)-2*GEO_PAD,
        quotient="身Z和左CPE角速度是消去平移后的显式恒等投影",
        derivation="两轮高度之差约束右CPE角率，已触地各轮的滚动式唯一给相位率；平面族内固定机身其它分量和足板姿态。各OC负根、OD/DP交圆、N16固定分支可逆。WA-L相位独立自由且不改变任何窗口，按原约定不指定。")

