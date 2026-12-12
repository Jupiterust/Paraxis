"""Closed scalar source-error proof and an independent same-point equation check."""
from study import *

def check_archived_coordinate_bounds(X,Q,k,card):
    rate=arr(card["directions"]["X"]["v"]); t=iv.mpf(X["t"]); z0=arr(Q["body"])
    guard=2e-12
    ts=[]
    for j in range(2):
        p=coords(X["position_reconstructed"][j])
        ep=np.asarray(Q["cpe"][j])[:,0]*k["CE"]
        # Q archived points, signed C and D roots, and the executed t input.
        # Use Q wheel and sole landmarks as the reference for left/right CE.
        C0=(arr(Q["wheels"][2*j]["center"])-k["w"]*arr(Q["foot"][j]))/(1-k["w"])
        ce0=arr(Q["foot"][j])-C0
        assert maxabs(ep-ce0)<1e-12
        w=interval(k["w"],guard);ce=interval(k["CE"],guard)
        oc=interval(k["OC"],guard);od=interval(k["OD"],guard)
        dp=interval(k["DP"],guard);cp=interval(k["CP"],guard)
        th=iv.mpf(float(rate[2]))*t if j==0 else iv.mpf(0.)
        vx,vz=[interval(ce0[z],guard) for z in (0,2)]
        vx,vz=vx*iv.cos(th)+vz*iv.sin(th),vz*iv.cos(th)-vx*iv.sin(th)
        x=interval(z0[0],guard)+t*interval(rate[0]*.001,guard)
        z=interval(z0[5],guard)+t*interval(rate[1]*.001,guard)
        wheel=interval(X["wheels"][2*j]["radius"],guard)
        cz=wheel-z-w*vz
        cx=-iv.sqrt(oc**2-cz**2)
        px=cx+cp/ce*vx;pz=cz+cp/ce*vz
        pnorm=iv.sqrt(px**2+pz**2)
        dproj=(od**2-dp**2+pnorm**2)/(2*pnorm)
        side=X["root"][j]["D_branch"]
        dperp=iv.mpf(float(side))*iv.sqrt(od**2-dproj**2)
        dx=(dproj*px-dperp*pz)/pnorm;dz=(dproj*pz+dperp*px)/pnorm
        ca,cb=(interval(v,guard) for v in k["aux"])
        poss=dict(O=(x,z),C=(x+cx,z+cz),D=(x+dx,z+dz),P=(x+px,z+pz),E=(x+cx+vx,z+cz+vz),
                  W=(x+cx+w*vx,z+cz+w*vz),A=(x+cx+(ca*vx-cb*vz)/ce,z+cz+(ca*vz+cb*vx)/ce))
        sign=interval(p["O"][1],guard)
        record={}
        for key,(Xv,Zv) in poss.items():
            ints=[outer(Xv),outer(sign),outer(Zv)]
            balls=[max(abs(x-ref) for x in limits) for limits,ref in zip(ints,p[key])]
            assert all(l[0]<=ref<=l[1] for l,ref in zip(ints,p[key])) and max(balls)<GEO_PAD
            record[key]=dict(interval_world_m=ints,max_error_m=max(balls))
        ts.append(record)
    return ts

def original_equations(X,k,model,completion,base_norm):
    U=arr(model["full_24"]); val=[]
    W=X["wheels"]
    test={"纯平移":np.array([1.,0.,0.]),"身高基":np.array([0.,1.,0.]),"左俯仰基":np.array([0.,0.,1.])}
    test.update({label:arr(data["input"]) for label,data in completion["shape_witnesses"].items()})
    for lab,v in test.items():
        output=U@v
        matrix=[]
        solerates=[]
        for i,x in enumerate(model["legs"]):
            V={k_:arr(mat)@v for k_,mat in x["points"].items()}
            P=coords(x["pose"])
            n=arr([0.,-1.,0.]);C=P["C"];D=P["D"];E=P["E"];L=P["P"];O=P["O"]
            beta=output[15+3*i]
            for p,q,tag in (("C","O","OC"),("D","O","OD"),("P","C","CP"),("P","D","DP"),("E","C","CE")):
                r=(P[p]-P[q]); matrix.append((r@(V[p]-V[q]))/np.linalg.norm(r))
            matrix.extend(V["W"]-V["C"]-k["w"]*(V["E"]-V["C"]))
            matrix.extend(V["P"]-V["C"]-k["CP"]/k["CE"]*(V["E"]-V["C"]))
            matrix.extend((V["E"]-V["C"])-beta*np.cross(EY,E-C))
            for idx,p in zip((2*i,2*i+1),("W","A")):
                if idx not in ACTIVE_WHEELS:continue
                w=W[idx]; center=arr(w["center"]);a=arr(w["axis"]);bb=beta*EY+output[20+idx]*a
                for c in w["contact_xyz_m"]:
                    matrix.extend(V[p]+np.cross(bb,arr(c)-center))
            legaxes=arr(model["full_axis_rates_deg"])@v
            signed=legaxes[8+2*i:10+2*i]
            nm=x["n16"]
            physical_theta=signed*DEG*nm["axis_sign"]
            diff=arr(nm["B"])*physical_theta-arr(nm["A"])[:,0]*beta
            matrix.extend(diff)
            solerates.append(V["E"]*1000)
        raw=maxabs(matrix)
        assert raw/.1<1e-8
        p=v[0]
        gdot=solerates[0][2]; dd=solerates[1][0]-solerates[0][0]
        sdot=solerates[0][0]-p
        if lab=="纯平移":
            assert max(abs(gdot),abs(dd),abs(sdot))<1e-11
        elif lab in completion["shape_witnesses"]:
            row=completion["shape_witnesses"][lab]
            assert maxabs(np.array([gdot,dd,sdot])-arr([-row["a_mm"],-row["b_mm"],row["S_rate_mm"]]))<1e-10
        val.append(dict(direction=lab,input=v,rates_24=output,raw_equation_residual_max_m=raw,scaled_equation_residual_max=raw/.1,
                        g_rate_mm=gdot,d_rate_mm=dd,S_rate_mm=sdot))
    return val

