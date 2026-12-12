"""Strict-root kinematics, AA2 mass model and bounded virtual-work reconstruction."""
from setup_strict import g, iv, ivf, vector, P

A, S, M, U, D, X = g.add, g.sub, g.mul, g.unit, g.dot, g.cross
enc=g.enc
X0=(1,0,0)


def sphere_angles(c,R,delta,length,l):
    ray=M(1/length,g.mxv(g.trans(R),delta))
    phi=iv.atan2(ray[0],-ray[2])
    theta=g.acos(ray[1])
    ar, gain=sphere_mapping(c,l,phi,theta)
    return (phi,theta),ar,gain


def sphere_mapping(c,l,phi,theta):
    alpha,beta=((60,50),(65,45))[l]
    a,b=iv.pi*alpha/180,iv.pi*beta/180
    sin,cos=iv.sin(theta),iv.cos(theta)
    ref=g.acos(-iv.cos(a)/iv.sin(b))
    out=[]
    slope=[]
    for sign in (-1,1):
        co=(-iv.cos(a)-sign*iv.cos(b)*cos)/(iv.sin(b)*sin)
        assert g.lower(1-co**2)>0.
        out.append(phi-iv.pi*enc(c["active_reference_deg"][l])/180-g.acos(co)+ref)
        slope.append((sign*iv.cos(b)+iv.cos(a)*cos)/(iv.sin(b)*sin**2*iv.sqrt(1-co**2)))
    return tuple(out),tuple(slope)


def combine(c,coord,normal):
    C,Dt=coord
    span=g.norm(S(Dt,C))
    u=M(1/span,S(Dt,C))
    lp=enc(c["design_lengths_m"][3])
    frac=enc(c["design_row"][4])
    cp=enc(c["design_lengths_m"][2])*frac
    proj=(cp**2-lp**2+span**2)/(2*span)
    discriminant=cp**2-proj**2
    assert g.lower(discriminant)>0.
    pt=A(C,A(M(proj,u),M(enc(c["p_forward_branch"])*iv.sqrt(discriminant),X(normal,u))))
    E=A(C,M(1/frac,S(pt,C)))
    return extended(c,C,Dt,pt,E,normal),discriminant


def extended(c,C,Dt,pt,E,n):
    direction=M(1/enc(c["design_lengths_m"][2]),S(E,C))
    W=A(C,M(enc(c["design_row"][6]),S(E,C)))
    A0=A(C,A(M(enc(c["design_row"][10])/1000,direction),M(enc(c["design_row"][12])/1000,X(n,direction))))
    return C,Dt,pt,E,W,A0


def local_forward(c,q,R):
    dirs=[(iv.sin(th)*iv.sin(ph),iv.cos(th),-iv.sin(th)*iv.cos(ph)) for ph,th in q]
    normal=U(X(*dirs))
    assert g.upper(normal[1])<0.
    local=[M(enc(l),u) for l,u in zip(c["design_lengths_m"][:2],dirs)]
    points,_=combine(c,local,normal)
    return [g.mxv(R,p) for p in points],g.mxv(R,normal)


def root_leg(c,body,j):
    R=g.rotation(body)
    origin=(body[0],body[1],body[5])
    sole=vector(c["frozen_feet_world_m"][j])
    O=A(origin,g.mxv(R,(0,enc(c["frozen_track_m"])*(2*j-1)/2,0)))
    h=enc(c["offset_m"])
    a=O[2]-sole[2]-h
    b=sole[1]-O[1]
    r=iv.atan2(b,a)
    real=g.norm((a,b))
    sc,cc=b/real,a/real
    off=(0,h*sc,h*(1-cc))
    E=A(sole,off)
    axis=U(S(E,O))
    u=U(S(X0,M(axis[0],axis)))
    n=U(X(axis,u))
    d=g.norm(S(E,O))
    end=(0,-d)
    oc,od,ce,dp=[enc(x) for x in c["design_lengths_m"]]
    signs=c["frozen_fivebar_planar_signs"]
    Cp,_,_=g.cc(end,oc,ce,signs[0])
    frac=enc(c["design_row"][4])
    Pp=A(M(1-frac,Cp),M(frac,end))
    Dp,_,_=g.cc(Pp,od,dp,signs[1])
    to_world=lambda p:A(O,A(M(p[0],u),M(-p[1],axis)))
    pts=extended(c,to_world(Cp),to_world(Dp),to_world(Pp),E,n)
    xx=M(1/ce,S(E,pts[0]))
    yy=M(-1,n)
    zz=X(xx,yy)
    LF=g.trans((xx,yy,zz))
    RR=g.rest(c)
    p=iv.atan2(D(LF[0],RR[2]),D(LF[0],RR[0]))
    piv=(A(sole,(0,0,h)),E,E)
    axes=(X0,g.mxv(g.rx(r),(0,1,0)),g.mxv(g.rx(r),g.mxv(g.ry(p),(0,0,1))))
    q=[]; act=[]; gains=[]
    for l in range(2):
        ang,tau,sl=sphere_angles(c,R,S(pts[l],O),(oc,od)[l],l)
        q.append(ang);act.extend(tau); gains.append(sl)
    wheel=[]
    for l,part,rad,width in ((4,pts[4],enc(c["design_row"][5])/1000,enc(.014)),
                            (5,pts[5],enc(c["design_row"][11])/1000,enc(.011))):
        wheel.append(part[2]-rad*iv.sqrt(1-n[2]**2)-width*abs(n[2]))
    return dict(hip=O,sole=sole,E=E,r=r,p=p,points=pts,axes=axes,pivots=piv,R=R,frame=LF,normal=n,
                q=q,act=act,gains=gains,wheel_gap=wheel)


def model(c,t):
    body=[enc(a)+t*(enc(b)-enc(a)) for a,b in zip(c["standard_reference_body"],c["next_reference_body"])]
    legs=[root_leg(c,body,j) for j in range(2)]
    # Fixed reference and mass distribution of the archived original AA2.
    R=legs[0]["R"]
    origin=(body[0],body[1],body[5])
    chassis=A(origin,g.mxv(R,vector(c["body_cg"])))
    segment=[enc(d)*enc(l) for d,l in zip((.52,.52,.40,.48),c["design_lengths_m"])]
    wm,am=enc(c["wheel_mass"]),enc(.23)+enc(c["added_aux"])
    sole_weight=enc(c["sole_mass_kg"])
    mw=[*segment,sole_weight,wm,am]
    part_masses=sum(enc(p["kg"]) for p in c["spec"]["parts"])
    body_mass=15-8*enc(.780)-2*(sum(mw)+part_masses)
    assert g.lower(body_mass)>0
    masses=[]
    first=M(body_mass,chassis)
    for motor in c["motor_table"]:
        ctr=A(origin,g.mxv(R,M(iv.mpf(1)/1000,vector(motor["math_body_center_mm"]))))
        first=A(first,M(enc(.780),ctr))
    for j,z in enumerate(legs):
        C,B,P0,E,W,A0=z["points"]
        O=z["hip"]
        cg_sole=A(z["sole"],A(vector(c["foot_cg"]),(enc(c["mass_delta_x"]),0,0)))
        centers=[M(iv.mpf(1)/2,A(a,b)) for a,b in ((O,C),(O,B),(C,E),(B,P0))]
        positions=[*centers,cg_sole,W,A0]
        hardware=[]
        for p in c["spec"]["parts"]:
            host=p["host"]
            k={"sole":0,"carrier":1,"CPE":2}[host]
            x,y,w=vector(p["offset_mm"])
            ofs=M(iv.mpf(1)/1000,(x,y*(1-2*j),w))
            ctrs=(z["sole"],z["pivots"][1],z["E"])
            rots=(((1,0,0),(0,1,0),(0,0,1)),g.rx(z["r"]),z["frame"])
            pos=A(ctrs[k],g.mxv(rots[k],ofs))
            hardware.append((k,enc(p["kg"]),pos))
        for kg,pos in list(zip(mw,positions))+[(kg,pos) for _,kg,pos in hardware]:
            first=A(first,M(kg,pos))
        z.update(rod_masses=segment,wm=wm,am=am,sole_weight=sole_weight,sole_CoM=cg_sole,hardware=hardware)
        masses.append((positions,hardware))
    cm=M(iv.mpf(1)/15,first)
    # W=147.15 exactly in the signed load equations; g=9.81 exactly.
    W=ivf(P("147.15"))
    grav=ivf(P("9.81"))
    for j,z in enumerate(legs):
        z["q_roll"]=z["r"]*(1-2*j)
        z["spring"]=enc(c["bp"])-enc(c["kp"])*z["q_roll"]
        # Sole and sole-host component y-centres coincide exactly with Roll pivot y.
        assert c["foot_cg"][1]==0.
        assert all(p["offset_mm"][1]==0. for p in c["spec"]["parts"] if p["host"]=="sole")
    left,right=legs
    yL,yR=[z["pivots"][0][1] for z in legs]
    target=left["spring"]-right["spring"]
    load_left=(target-W*(yR-cm[1]))/(yL-yR)
    if t==iv.mpf(0):
        # Structural symmetry, which is independently compared to the interval below.
        for l,r in zip(c["motor_table"][:4],c["motor_table"][4:]):
            x,y,z=l["math_body_center_mm"]
            assert r["math_body_center_mm"]==[x,-y,z]
        assert abs(g.middle(cm[1]) if hasattr(g,"middle") else float(cm[1].mid)) < 1e-27
        cm=(cm[0],iv.mpf(0),cm[2])
        load_left=W/2
    resultant=(0,0,W)
    h=(*resultant,*X(cm,resultant),load_left,left["spring"])
    return dict(H=h,CoM=cm,first_moment=first,legs=legs,g=grav,W=W,body_mass=body_mass)


def leg_motors(c,z,extF,extM,gg):
    # Reconstruct the same centered finite difference angular/linear Jacobian
    # of support.static_state, at the strict kinematic state, using interval arithmetic.
    R=z["R"]
    xyz=z["points"]
    forward=M(1/enc(c["design_lengths_m"][2]),S(xyz[3],xyz[0]))
    y=M(-1,z["normal"]); zz=X(forward,y)
    q=[v for part in z["q"] for v in part]
    step=enc(1e-6)
    gen=[]
    for k in range(4):
        pp=[q[i]+(step if i==k else 0) for i in range(4)]
        mm=[q[i]-(step if i==k else 0) for i in range(4)]
        ps,ns=local_forward(c,[pp[:2],pp[2:]],R)
        ms,ng=local_forward(c,[mm[:2],mm[2:]],R)
        J=[M(1/(2*step),S(a,b)) for a,b in zip(ps,ms)]
        dX=M(1/enc(c["design_lengths_m"][2]),S(J[3],J[0]))
        dY=M(-1/(2*step),S(ns,ng))
        dZ=A(X(dX,y),X(forward,dY))
        aa=M(iv.mpf(1)/2,A(A(X(forward,dX),X(y,dY)),X(zz,dZ)))
        j0,j1,j2,j3,jw,ja=J
        rods=z["rod_masses"]
        mass_derivative=sum(a*v[2] for a,v in zip(rods,(M(iv.mpf(1)/2,j0),M(iv.mpf(1)/2,j1),
                             M(iv.mpf(1)/2,A(j0,j3)),M(iv.mpf(1)/2,A(j1,j2)))))
        mass_derivative+=z["wm"]*jw[2]+z["am"]*ja[2]
        gen.append(-gg*mass_derivative+D(j3,extF)+D(aa,extM))
    tor=[]
    for k,(u,v) in enumerate(z["gains"]):
        a,b=gen[2*k:2*k+2]
        assert g.lower(v-u)>0
        g2=(b-u*a)/(v-u)
        g1=a-g2
        tor.extend([-g1,-g2])
    return tor
