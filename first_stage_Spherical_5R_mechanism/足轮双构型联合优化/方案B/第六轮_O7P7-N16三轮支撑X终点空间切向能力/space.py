"""Analytic X_End velocity constraints. All files are read as data."""
from itertools import combinations
from audit import *
from mpmath import iv
from scipy.spatial.transform import Rotation

iv.dps=55
EX,EY,UP=np.eye(3)
ROW_UNIT=.1
COL_SCALE=np.r_[[.1]*3,[1.]*21]
DEG=np.pi/180.
COLUMNS=["B_v"+x for x in "xyz"]+["B_w"+x for x in "xyz"]+[
    s+"_"+q for s in "LR" for q in ("phi1","theta1","phi2","theta2")]+[
    s+"_"+q for s in "LR" for q in ("roll_S_to_I","pitch_I_to_CPE","sole_world_yaw")]+[q+"_spin" for q in WHEELS]
PARAMETERS=["body_X_mm","body_Z_mm","left_CPE_world_pitch_rad","body_roll_world_rad","body_pitch_world_rad","body_yaw_world_rad","air_WA_L_spin_rad"]

def ivp(x,pad=1e-9):return iv.mpf(float(x))+iv.mpf([-pad,pad])
def outs(x):return [np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)]
def skew(x):
    u,v,w=x
    return np.array([[0,-w,v],[w,0,-u],[-v,u,0.]])
def basis(r):return np.linalg.svd(r,full_matrices=True)

def orient(body):
    return Rotation.from_euler("xyz",a(body)[2:5]*[1,-1,1])

def nrmap(p,side,X,k,spec):
    i=int(side=="R")
    def get(col):return a(json.loads(spec[col]))
    axis=get("crank_axes_math");sgn=get("theta_to_physical_sign")
    O=get("drive_station_midpoints_m"); arm=get("output_crank_eye_E0_m")-O
    d=a(X["cranks"][2*i:2*i+2])*DEG*sgn
    curve=arm*np.cos(d)[:,None]+np.cross(axis,arm)*np.sin(d)[:,None]
    dt=np.cross(axis,curve)
    actual_pitch=np.arctan2(-(p["E"]-p["C"])[2],(p["E"]-p["C"])[0])
    pitch=actual_pitch-k["chart_neutral_pitch_rad"][i]
    py=Rotation.from_euler("y",-pitch).as_matrix()
    sole=p["E"]
    eyes0=np.array([[0.,(1-2*i)*.030,-.030],[0.,-(1-2*i)*.030,-.030]])
    V=eyes0@py.T
    length=get("L_eye_mm")*.001
    n=(V-O-curve)/length[:,None]
    A=np.stack((np.cross(-EY,V),np.cross(-(1-2*i)*py@EX,(eyes0-.014*UP)@py.T)),axis=-1)
    A=np.einsum("ij,ijk->ik",n,A)
    B=np.einsum("ij,ij->i",n,dt)
    assert mx(np.linalg.norm(V-O-curve,axis=1)-length)<1e-12
    assert np.array_equal(np.sign(B),get("E0_branch"))
    assert abs(min(abs(B))-X["space"][i]["resolution"]["min_B"])<1e-12
    assert min(abs(B))>2e-2
    return dict(B=B,A=A,axis_sign=sgn,signed_map=sgn[:,None]*A/B[:,None],physical_axis=get("physical_drive_axis"),
                chart_angle_deg=np.rad2deg(d),pitch=pitch,sole=sole,raw_skew_axes=axis,branch=np.sign(B))

def contact_map(m,center,axis,arm,j):
    V=m["points"][center]-skew(arm)@m["CPE_omega"]
    V[:,20+j]+=np.cross(axis,arm)
    return V

def assembly(X,k,spec,geo,forces):
    body=a(X["body"])[[0,1,5]]
    by=orient(X["body"]).as_matrix()[:,1]
    assert mx(by-EY)<1e-12
    Om=np.zeros((3,24));Om[:,3:6]=np.eye(3)
    Vb=np.zeros((3,24));Vb[:,:3]=np.eye(3)
    H=[];constraints=[];contact=[];edge=[]
    for i,side in enumerate("LR"):
        j=6+4*i;ak=14+3*i
        p={name:a(x) for name,x in X["position_reconstructed"][i].items()}
        at=p["O"];C,D,P,E=(p[z] for z in ("C","D","P","E"))
        n=a(X["wheels"][2*i]["axis"])
        assert mx(n+EY)<1e-12 and mx(a(X["rotation"])[[0,2]])<1e-12
        vh=Vb-skew(at-body)@Om
        U=[]
        for g,q in enumerate((C,D)):
            v=vh-skew(q-at)@Om
            v[:,j+2*g]=-np.cross(EY,q-at)
            v[:,j+2*g+1]=-EY*k[("OC","OD")[g]]
            U.append(v)
        VC,VD=U
        N=np.cross(C-at,D-at)
        dN=-skew(D-at)@(VC-vh)+skew(C-at)@(VD-vh)
        Vn=np.sign(n@N)*(np.eye(3)-np.outer(n,n))@dN/np.linalg.norm(N)
        J=np.stack((P-C,P-D,n))
        B=np.stack(((P-C)@VC,(P-D)@VD,n@vh-(P-at)@Vn))
        VP=np.linalg.solve(J,B)
        VE=VC+k["CE"]/k["CP"]*(VP-VC)
        vt=(VE-VC)/k["CE"]
        t=(E-C)/k["CE"]
        D3=-skew(-n)@vt-skew(t)@Vn
        VA=VC+k["aux"][0]*vt+k["aux"][1]*(-skew(t)@Vn+skew(n)@vt)
        omega=.5*(skew(t)@vt+skew(-n)@(-Vn)+skew(np.cross(t,-n))@D3)
        angle=omega.copy();angle[:,ak:ak+3]-=np.eye(3)
        constraints.extend([dict(name=side+" angular "+d,kind="rotation",row=v,scale=1.) for d,v in zip("xyz",angle)])
        sole=VE.copy()
        sole[:,ak]-=.014*EY
        yaw=np.eye(24)[ak+2]
        facegeo=geo[side]["geometry"]["coordinates"][0][:-1]
        face=np.c_[a(facegeo)*.001,np.full(len(facegeo),geo[side]["properties"]["z_contact_mm"]*.001)]
        face_velocity=[sole+np.outer(np.cross(UP,q),yaw) for q in face]
        assert len(face)==8 and mx((face+E)[:,2]-X["foot_gaps_mm"][i]/1000)<1e-12
        # Output axes: same upper spherical differential used at theta=90.
        axes=np.zeros((4,24))
        for q,(alpha,beta) in enumerate(np.deg2rad([[60,50],[65,45]])):
            cos_arg=-np.cos(alpha)/np.sin(beta)
            gain=np.cos(beta)/(np.sin(beta)*np.sqrt(1-cos_arg*cos_arg))
            axes[2*q:2*q+2,j+2*q]=1.
            axes[2*q:2*q+2,j+2*q+1]=[-gain,gain]
        N16=nrmap(p,side,X,k,spec[side])
        cr=np.zeros((2,24));cr[:,ak+1]=N16["signed_map"][:,0];cr[:,ak]=(1-2*i)*N16["signed_map"][:,1]
        obj=dict(side=side,p=p,points=dict(O=vh,C=VC,D=VD,P=VP,E=VE,W=VC+k["w"]*(VE-VC),A=VA),
           CPE_omega=omega,sole=sole,sole_yaw=yaw,ankle_angle=angle,upper_rates_rad=axes,N16_rates_rad=cr,
           N16=N16,material_m=face+E,material_vel=face_velocity,lower_active_J=J,lower_rhs=B)
        H.append(obj)
        for l,key in enumerate(("W","A")):
            j0=2*i+l
            w=X["wheels"][j0];axis=a(w["axis"]);c=a(w["center"]);rr=w["radius"]
            dirs=a([UP,w["longitudinal"],w["lateral"]])
            for idx,data in enumerate(w["contact_xyz_m"]):
                arm=a(data)-c
                value=contact_map(obj,key,axis,arm,j0)
                nom=[]
                for f in forces:
                    fw=f["whole_witness"]["all_wheels"][j0]
                    for point,load in zip(fw["force_points_m"],fw["forces_N"]):
                        if mx(a(point)-data)<1e-10:
                            nom.append(load[2]);break
                    else:nom.append(0.)
                assert len(nom)==2 and (all(x>0. for x in nom) or nom==[0.,0.])
                contact.append(dict(wheel=w["wheel"],index=idx,physical_side=side,axial_coordinate_m=axis@arm,
                   normal_residual_m=data[2],axis=axis,center_m=c,point_m=data,nominal_load_N=nom,
                   positive=bool(min(nom)>0 and j0 in KEEP),held_default=j0 in KEEP,
                   raw_velocity_xyz=value,rows=dirs@value))
            if l==0:
                # phase3.py chooses the lower endpoint of the 28 mm main
                # cylinder when cambered; at zero camber the entire generator
                # is a zero-gap geometric boundary. Keep the loaded archived
                # center and enforce both endpoint unilateral limits.
                for x in (-.014,.014):
                    arm=-rr*UP+x*axis
                    val=contact_map(obj,key,axis,arm,j0)
                    edge.append(dict(wheel=w["wheel"],side=side,axial_coordinate_m=x,point_m=c+arm,normal=val[2],
                         kind="非穿透，实体代理为有限宽圆柱，不分配新反力"))
    return H,constraints,contact,edge

def parametric(X,k,legs):
    """Seven independent columns including the objective-invariant air rotor."""
    basis=np.zeros((24,7))
    basis[0,0]=.001;basis[2,1]=.001
    basis[3,3]=basis[4,4]=basis[5,5]=1.
    basis[21,6]=1.
    B=Rotation.from_euler("xyz",a(X["body"])[2:5]*[1,-1,1]).as_matrix()
    orientation_map=B[:,1]
    ref0=a(X["body"])[[0,1,5]]
    oracles=[]
    for i,L in enumerate(legs):
        p=L["p"];OO=p["O"];C,D,P,E,W,A=(p[t] for t in ("C","D","P","E","W","A"))
        O= basis[:3]-skew(OO-ref0)@basis[3:6]
        beta=np.eye(7)[2]*(1-i)
        ve_c=np.outer(np.cross(EY,E-C),beta)
        zC=-k["w"]*ve_c[2]
        xC=O[0]+(C-OO)[2]/(C-OO)[0]*(O[2]-zC)
        vc=np.vstack((xC,np.zeros(7),zC))
        vp=vc+k["CP"]/k["CE"]*ve_c
        d=D-OO;ell=P-D
        solve=np.array([[d[0],d[2]],[ell[0],ell[2]]])
        vd2=np.linalg.solve(solve,np.stack((d@O,ell@vp)))
        vd=np.vstack((vd2[0],np.zeros(7),vd2[1]))
        for g,(pt,vv,ll) in enumerate(((C,vc,k["OC"]),(D,vd,k["OD"]))):
            a0=pt-OO
            rel=vv-O+skew(a0)@basis[3:6]
            ph=-np.cross(orientation_map,a0)
            basis[6+4*i+2*g]=ph@rel/(ll*ll)
            basis[7+4*i+2*g]=-orientation_map@rel/ll
        basis[15+3*i]=beta
        vcpe=np.outer(EY,beta)
        vw=vc+k["w"]*ve_c
        va=vc+(k["aux"][0]*ve_c+k["aux"][1]*np.cross(-EY,ve_c.T).T)/k["CE"]
        for w,vv in zip((2*i,2*i+1),(vw,va)):
            if w in KEEP:
                card=X["wheels"][w]
                ax=a(card["axis"])
                basis[20+w]=np.cross(ax,UP)@vv/card["radius"]-ax@vcpe
        oracles.append(dict(O=O,C=vc,D=vd,P=vp,E=vc+ve_c,W=vw,A=va))
    return basis,oracles

def report_rank(J,scale,basis,n):
    Js=J*COL_SCALE/scale[:,None]
    _,s,vh=np.linalg.svd(Js,full_matrices=True)
    thresholds=[1e-11,1e-9,1e-7]
    ranks=[int(sum(s>e)) for e in thresholds]
    if n is not None:
        assert min(s[:n])>2e-6 and mx(J@basis)<1e-10 and ranks==[n]*3
        lower=float(s[n-1]-2e-6)
    else:lower=None
    rank=ranks[1]
    return dict(cols=J.shape[1],row_count=J.shape[0],rank_lower=n,rank_upper=n,sv=s,ranks_at_thresholds=ranks,thresholds=thresholds,
       coefficient_operator_error_guard=2e-6,minimum_nonzero_singular_lower=lower,
       nullspace_scaled=vh[rank:].T,scaled_residual=mx((J@basis)/scale[:,None]))

def branches(X,legs,ank,contacts,edges,B):
    positive=[q for q in contacts if q["positive"]]
    zeros=[q for q in contacts if q["held_default"] and not q["positive"]]
    assert [(p["wheel"],p["index"]) for p in positive]==[("WM-L",0),("WM-R",0),("WA-R",3)]
    assert all(p["wheel"]=="WA-R" for p in zeros) and len(zeros)==3
    allrows=[]
    result=[]
    cam=[]
    margin=[]
    for i in range(2):
        e0,e1=edges[2*i:2*i+2]
        q=positive[i]
        assert q["wheel"]==e0["wheel"]
        assert mx(e0["normal"]+e1["normal"]-2*q["rows"][0])<1e-12
        # At the center equality, G− and G+ are negatives (scaled). Thus
        # both unilateral inequalities imply exactly zero CPE roll rate.
        ne=(e0["normal"]-e1["normal"])/(.028)
        assert mx(ne-legs[i]["CPE_omega"][0])<1e-12
        cam.append(dict(name="Camber "+e0["side"],kind="rotation",row=ne,scale=1.))
    for n in range(4):
        for kept in combinations(range(3),n):
            data=positive+[zeros[k] for k in kept]
            eps=[q["normal"] for q in edges]+[zeros[k]["rows"][0] for k in range(3) if k not in kept]
            core=ank[:]+[dict(name=q["wheel"]+" "+str(q["index"])+" "+lbl,kind="contact",row=v,scale=.1)
                         for q in data for lbl,v in zip(("normal","roll","lateral"),q["rows"])]
            pin=core+cam
            J=a([q["row"] for q in pin]);ss=a([q["scale"] for q in pin])
            G=a(eps)
            diag=report_rank(J,ss,B,17)
            assert mx(G@B)<1e-12
            result.append(dict(id="K"+"".join(str(i) for i in kept) if kept else "Knone",
               zero_WA_R_points_held_list=[zeros[k]["index"] for k in kept],positive_points=[[p["wheel"],p["index"]] for p in positive],
               separate_WA_R_points=[zeros[k]["index"] for k in range(3) if k not in kept],raw_J=a([q["row"] for q in core]),
               raw_J_row_order=[q["name"] for q in core],G=G,G_column_unit="m/单位进度",equivalent_J=J,J_row_order=[q["name"] for q in pin],
               left_right_main_rim_unilateral_to_equal="同轮正载中点法向=0；±14mm轮缘的两不等式之和为零，所以各自率为零",
               row_scale=ss,rank=diag,raw_J_numeric_rank=np.linalg.matrix_rank(a([q["row"] for q in core]),tol=1e-9),
               null_dimension=7,cone_lineality=7,cone="等价于完整 7 维核。设放开的零载胎带点仍相切。",
               strictly_open_WA_R_point_count=0))
    return result,cam

