"""Only analytic first derivatives at the eight signed archive states."""
import numpy as np
from scipy.spatial.transform import Rotation
from audit_inputs import output

EX,EY,UP=np.eye(3)
PHASE=np.deg2rad([-70,65])
EPS=np.finfo(float).eps
COLUMNS=["body_v"+v for v in "xyz"]+["body_w"+v for v in "xyz"]+[
    f"{s}_{j}" for s in "LR" for j in ("phi1","theta1","phi2","theta2")]+[
    f"{s}_{j}" for s in "LR" for j in ("roll_sole_to_I","pitch_I_to_CPE","sole_world_yaw")]+[
    "WM-L_spin","WA-L_spin","WM-R_spin","WA-R_spin"]
SCALE=np.r_[[.1]*3,[1.]*21]
WM=(0,2)
KEEP=(0,2,3)
def maxabs(a):return float(np.max(abs(np.asarray(a)),initial=0))
def skew(x):
    a,b,c=x
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
def rot(p):
    return Rotation.from_euler("xyz",np.array(p)[2:5]*[1,-1,1])
def origin(p):return np.array(p)[[0,1,5]]
def unpack(row,load):
    if load:
        w=load[0]["witness"]
        assert maxabs(np.array(w["body"])-row["body"])<1e-12
        return np.deg2rad(w["angle_deg"]).reshape(2,2,2),np.deg2rad(w["curve_deg"]).reshape(2,2)
    return np.deg2rad(row["joint_deg"]).reshape(2,2,2),np.deg2rad(row["ankle_deg"])
def cal(anchors):
    a=anchors[0]
    o=np.array([0.,-.125,.45])
    pts={q["name"]:q["r"] for q in a["mass"]["parts"]}
    c=2*np.array(pts["L_OC"])-o
    dd=2*np.array(pts["L_OD"])-o
    p=2*np.array(pts["L_DP"])-dd
    e=np.array(a["wheel"][0]["sole_world_m"])
    w=np.array(a["wheel"][0]["center"])
    aa=np.array(a["wheel"][1]["center"])
    unit=(e-c)/np.linalg.norm(e-c)
    coat=np.column_stack((unit,np.cross(-EY,unit)))
    result=dict(track=.25,OC=np.linalg.norm(c-o),OD=np.linalg.norm(dd-o),CE=np.linalg.norm(e-c),
                CP=np.linalg.norm(p-c),DP=np.linalg.norm(p-dd),w=np.dot(w-c,unit)/np.linalg.norm(e-c),
                aux=coat.T@(aa-c),cross_branch=np.sign(np.cross(dd-c,p-c)@(-EY)))
    assert maxabs(e-(2*np.array(pts["L_CPE"])-c))<1e-13
    assert maxabs(coat@result["aux"]-(aa-c))<1e-13
    return result
def chart_neutral(row,k):
    matrix=rot(row["body"]).as_matrix()
    ao=np.deg2rad(row["joint_deg"]).reshape(2,2,2)
    angles=[]
    for i in range(2):
        O=origin(row["body"])+(i-.5)*k["track"]*matrix[:,1]
        phi=ao[i,0].mean()+PHASE[0]
        C=O+k["OC"]*matrix@np.array([np.sin(phi),0.,-np.cos(phi)])
        u=np.array(row["sole_xyz"][i])-C
        world_pitch=np.arctan2(-u[2],u[0])
        angles.append(world_pitch-np.deg2rad(row["geom"]["st_ankle_deg"][i][1]))
    return np.array(angles)

def ref_model(rows,ep,frame80):
    begin=np.array(ep["pose"])
    end=np.array(frame80["x_world_m_rad"])
    sole0=np.array(ep["stance"])
    raw=rows[5]
    foot_slope=(np.array(raw["ref_foot"])-sole0)/raw["s"]
    assert maxabs((sole0+foot_slope)[:,:2]-frame80["geometry"]["foot_xy_m"])<1e-12
    omega=(rot(end)*rot(begin).inv()).as_rotvec()
    def at(r):
        s=r["s"]
        R=Rotation.from_rotvec(s*omega)*rot(begin)
        x=(1-s)*begin+s*end
        x[2:5]=R.as_euler("xyz")*[1,-1,1]
        pf=sole0+s*foot_slope
        if "ref_pose" in r:
            assert maxabs(x-r["ref_pose"])<1e-12 and maxabs(pf-r["ref_foot"])<1e-12,r["row"]
        return x,pf
    return at,origin(end)-origin(begin),omega,foot_slope
def angular_log(local,omega):
    # World-left rate: Rerr'= [omega_body-Rerr omega_ref]x Rerr.
    u=local.as_rotvec()
    n=np.linalg.norm(u)
    X=skew(u)
    coeff=(1./12+n*n/720) if n<1e-3 else (1-.5*n/np.tan(n/2))/n**2
    return (np.eye(3)-.5*X+coeff*X@X)@omega
def upper_gain():
    gain=[]
    for a,b in np.deg2rad([[60,50],[65,45]]):
        x=-np.cos(a)/np.sin(b)
        gain.append(np.array([-1.,+1.])*np.cos(b)/(np.sin(b)*np.sqrt(1-x*x)))
    return np.array(gain)
def n16_jac(angles,curve,raw,side):
    sign=(-1.)**side
    q,pitch=angles
    G={k:np.array(__import__("json").loads(raw[v])) for k,v in
      dict(a="crank_axes_math",o="drive_station_midpoints_m",r0="output_crank_eye_E0_m",
           sense="theta_to_physical_sign",L="L_eye_mm",branch="E0_branch").items()}
    e0=G["r0"]-G["o"]
    tangent=np.cross(G["a"],e0)
    t=G["sense"]*curve
    arm=np.cos(t)[:,None]*e0+np.sin(t)[:,None]*tangent
    z=.014*UP
    r=np.array([[0,sign*.030,-.030],[0,-sign*.030,-.030]])
    y=Rotation.from_rotvec(-pitch*EY).as_matrix()
    x=Rotation.from_rotvec(-q*EX).as_matrix()
    h=(r-z)@x.T
    pt=(h+z)@y.T
    rr=pt-G["o"]-arm
    nn=rr/(G["L"]*.001)[:,None]
    D=np.stack((np.cross(-EY,pt),np.cross(-sign*(y@EX),h@y.T)),axis=-1)
    A=np.einsum("ij,ijk->ik",nn,D)
    B=np.einsum("ij,ij->i",nn,np.cross(G["a"],arm))
    J=G["sense"][:,None]*A/B[:,None]
    rod_error=maxabs(np.linalg.norm(rr,axis=1)-G["L"]*.001)
    assert rod_error<1e-10 and np.isfinite(J).all() and np.all(np.sign(B)==G["branch"]),(side,rod_error,B,G["branch"])
    return J,dict(A=A,B=B,branch=np.sign(B),rod_length_residual_m=rod_error)
def tangent(row,loads,k,profiles,params):
    act,curve=unpack(row,loads)
    p0=origin(row["body"])
    R=rot(row["body"]).as_matrix()
    h=R[:,1]
    assert maxabs(h-EY)<1e-12
    assert maxabs(np.array(row["theta"])-90.)<1e-10
    matrix=[];sc=[];names=[]; feet=[];omegas=[];Jleg=[];Jfoot=[]; jac_records=[]
    shaft_rows=[];body_points=[]; q_dot_maps=[]; floor_geometry=[]
    wheel_feed=[]
    Vb=np.zeros((3,24))
    Vb[:,:3]=np.eye(3)
    Wb=np.zeros((3,24))
    Wb[:,3:6]=np.eye(3)
    def add(v,label,measure):
        for n,r in zip(label,np.atleast_2d(v)):
            names.append(dict(name=n,unit=measure));matrix.append(r);sc.append(.1 if measure=="m/s" else 1.)
    errors=[]
    for i,side in enumerate("LR"):
        H=p0+(i-.5)*k["track"]*h
        S=np.array(row["sole_xyz"][i])
        wheels=row["wheels"][2*i:2*i+2]
        phi=act[i].mean(axis=1)+PHASE
        rad=np.array([k["OC"],k["OD"]])
        loc=np.c_[np.sin(phi),[0.,0.],-np.cos(phi)]
        C,D=(rad[:,None]*loc)@R.T+H
        # At archived Roll=0, E coincides with S by z-Rx z, with no re-closure.
        E=S.copy()
        P=C+(E-C)*k["CP"]/k["CE"]
        U=(E-C)/k["CE"]
        n=np.array(wheels[0]["axis"])
        A_expected=C+k["aux"][0]*U+k["aux"][1]*np.cross(n,U)
        W_expected=C+k["w"]*(E-C)
        save_arm=np.array([np.linalg.norm(E-C)-k["CE"],np.linalg.norm(P-D)-k["DP"]])
        errors.extend([maxabs(W_expected-wheels[0]["center"]),maxabs(A_expected-wheels[1]["center"]),maxabs(save_arm)])
        assert np.sign(np.cross(D-C,P-C)@n)==k["cross_branch"]
        assert maxabs(n+EY)<1e-12
        ankle_rotation=Rotation.from_matrix(np.column_stack((U,-n,np.cross(U,-n)))).as_euler("XYZ")
        ankle_rotation[1]-=k["chart_neutral_pitch_rad"][i]
        if row.get("geom"):
            assert maxabs(np.rad2deg(ankle_rotation)-row["geom"]["st_ankle_deg"][i])<1e-10
        assert maxabs(ankle_rotation[[0,2]])<1e-12
        V_H=Vb-skew(H-p0)@Wb
        V_cd=[]
        ia=6+4*i
        for g,a in enumerate([C,D]):
            V=V_H-skew(a-H)@Wb
            V[:,ia+2*g]=-np.cross(h,a-H)
            V[:,ia+2*g+1]=-h*rad[g]
            V_cd.append(V)
        V_C,V_D=V_cd
        N=np.cross(C-H,D-H)
        dN=-skew(D-H)@(V_C-V_H)+skew(C-H)@(V_D-V_H)
        V_n=np.sign(n@N)*(np.eye(3)-np.outer(n,n))@dN/np.linalg.norm(N)
        L=np.stack((P-C,P-D,n))
        E1=np.stack(((P-C)@V_C,(P-D)@V_D,n@V_H-(P-H)@V_n))
        # Linear algebra for the known tangent mapping, never an iterative closure.
        V_P=np.linalg.inv(L)@E1
        V_E=V_C+(V_P-V_C)*k["CE"]/k["CP"]
        V_U=(V_E-V_C)/k["CE"]
        A3=np.cross(U,-n)
        V_A3=-skew(-n)@V_U-skew(U)@V_n
        omega=.5*(skew(U)@V_U+skew(-n)@(-V_n)+skew(A3)@V_A3)
        j=14+3*i
        ang=omega.copy()
        ang[:,j:j+3]-=np.eye(3)
        add(ang,[f"{side}.sole_CPE_omega_{x}" for x in "xyz"],"rad/s")
        sole=V_E.copy()
        sole[:,j]-=.014*EY
        feet.append(sole)
        omegas.append(omega)
        for tag,wheel,V_W in zip(("WM","WA"),wheels,(V_C+k["w"]*(V_E-V_C),
                V_C+k["aux"][0]*V_U+k["aux"][1]*(-skew(U)@V_n+skew(n)@V_U))):
            direction=np.asarray(wheel["longitudinal"])
            lat=np.asarray(wheel["lateral"])
            q0=2*i+(tag=="WA")
            wheel_feed.append(V_W)
            for bb,point in enumerate(wheel["contact_xyz_m"]):
                arm=np.array(point)-wheel["center"]
                material=V_W-skew(arm)@omega
                material[:,20+q0]+=np.cross(n,arm)
                if q0!=1:
                    add(np.stack((UP,direction,lat))@material,
                        [f"{tag}-{side}.{bb}.{name}" for name in ("normal","roll","lateral")],"m/s")
                else:
                    shaft_rows.append(material[2])
        arc_rates=np.zeros((4,24))
        gains=upper_gain()
        for g in range(2):
            arc_rates[2*g:2*g+2,ia+2*g]=1
            arc_rates[2*g:2*g+2,ia+2*g+1]=gains[g]
        Jleg.append(arc_rates)
        J,nrec=n16_jac(ankle_rotation[:2],curve[i],params[side],i)
        JJ=np.zeros((2,24))
        JJ[:,j+1]=J[:,0]
        JJ[:,j]=J[:,1]*(1-2*i)
        Jfoot.append(JJ)
        jac_records.append(nrec)
        body_points.append(dict(O=H,C=C,D=D,P=P,E=E,W=wheels[0]["center"],A=wheels[1]["center"],
                                S=S,CPE_axis=n,q_phi_rad=phi,leg_amplification=1/np.linalg.svd(L,compute_uv=False)[-1]))
        q_dot_maps.append(dict(V_H=V_H,V_C=V_C,V_D=V_D,V_P=V_P,V_E=V_E))
        data=profiles[side]
        polygon=np.c_[np.array(data["xy"])*.001,np.full(len(data["xy"]),data["z"]*.001)]
        co=S+polygon
        rows=np.repeat(sole[None,...],len(co),axis=0)
        qyaw=np.cross(UP,polygon)
        rows[:,:,j+2]+=qyaw
        assert maxabs(co[:,2]-row["g_foot"][i])<1e-12
        floor_geometry.append(dict(local_m=polygon,world_m=co,height_error_m=maxabs(co[:,2]-row["g_foot"][i]),
                              point_velocity=rows,lower_face_mm=-50,slab_thickness_mm=8))
    error=max(errors)
    assert error<1e-10,(row["row"],errors)
    raw=np.array(matrix)
    scale=np.array(sc)
    scaled=raw*SCALE/scale[:,None]
    _,sv,vh=np.linalg.svd(scaled,full_matrices=True)
    tol=max(scaled.shape)*EPS*sv[0]
    ranks=[int(np.count_nonzero(sv>tol*t)) for t in (.1,1,10,100)]
    return dict(raw=raw,scaled=scaled,rows=names,cols=COLUMNS,row_scale=scale,col_scale=SCALE,
                singular=sv,tol=tol,ranks=ranks,basis=vh[ranks[1]:].T,feet=feet,omegas=omegas,
                leg=np.vstack(Jleg),foot=np.vstack(Jfoot),N16_closure=jac_records,release_rows=np.array(shaft_rows),
                wheel_vel=wheel_feed,points=body_points,q_dot_maps=q_dot_maps,sole=floor_geometry,geometry_error_m=error)
def planar(T,dx,dz,bend):
    v=np.zeros(24)
    v[[0,2]]=dx,dz
    # Each main wheel fixes C_z + w (E-C)_z. Obtain w from the archived W.
    for i,p in enumerate(T["points"]):
        O,C,D,P,E,W=(p[k] for k in ("O","C","D","P","E","W"))
        w=(W-C)@(E-C)/np.linalg.norm(E-C)**2
        cp=(P-C)@(E-C)/np.linalg.norm(E-C)**2
        bend_i=bend if i==0 else 0.
        v_ce=bend_i*np.cross(EY,E-C)
        dc_z=-w*v_ce[2] # global derivative since wheels fix z; C and O relative derivative below
        dc_x=dx+(C-O)[2]/(C-O)[0]*(dz+w*v_ce[2])
        vc=np.array([dc_x,0.,dc_z])
        vp=vc+cp*v_ce
        vd0=np.array([dx,0.,dz])
        perp=-np.cross(EY,D-O)
        dphi1=-(vc[0]-dx)/(C-O)[2]
        dphi2=(P-D)@(vp-vd0)/((P-D)@perp)
        v[6+i*4]=dphi1
        v[8+i*4]=dphi2
        v[15+i*3]=bend_i
    for q in KEEP:
        vv=T["wheel_vel"][q]@v
        # All archived axes are -Y, so dot(v,a×ez)=-v_x.
        i=q//2
        p=T["points"][i]
        pw=p["W"] if q%2==0 else p["A"]
        radius=pw[2]
        v[20+q]=-vv[0]/radius+T["omegas"][i][1]@v
    return v

