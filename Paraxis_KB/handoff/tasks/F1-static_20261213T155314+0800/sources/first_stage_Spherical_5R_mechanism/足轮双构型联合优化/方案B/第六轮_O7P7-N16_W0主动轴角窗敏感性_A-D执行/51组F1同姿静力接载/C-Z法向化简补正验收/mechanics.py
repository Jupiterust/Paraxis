"""Assemble the fixed F1 load maps, without a geometric pose evaluation."""
from math import fsum,pi
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

G=9.81
EX,EY,EZ=np.eye(3)
W=np.array([0.,0.,-G])
Z=.014*EZ
MIRROR=np.array([1.,-1.,1.])
CAPS=np.array([11.16]*8+[10.]*4)
AXES=tuple([f"{s}_M{k}" for s in "LR" for k in range(1,5)]+[f"{s}_N16_{k}" for s in "LR" for k in (1,2)])
HOSTS=("sole","carrier","CPE")
GROUPS=((60.,50.),(65.,45.))

def skew(v):
    x,y,z=v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])


def lower(src,helpers):
    raw=src["raw"]
    geo=raw["geom"]
    par=src["design"]
    ana,circle,_,_,_=helpers
    f=float(par["row"][4])
    d=ana.Design(*par["lengths"],f,par["wheel_ratio"],tuple(par["caster_offset"]),par["side"][2])
    if d.branch!=par["side"][2]:
        raise ValueError("frozen lower branch differs")
    xyz=np.asarray([s["xyz"] for s in geo["frames"]])
    normals=np.asarray([s["n"] for s in geo["frames"]])
    q=np.asarray(raw["spherical"]["q"])
    R=np.asarray(geo["world_R"])
    hip=np.asarray(geo["origins"])
    frames=dict(q=q[None],world_R=R[None],hip=hip[None],points=xyz[None],norm=normals[None],
                feet=np.asarray(raw["footprint_world"])[None],com=np.zeros((1,3)))
    c=ana.static_state(d,frames,GROUPS,np.deg2rad([-70.,65.]))
    assert np.max(abs(np.rad2deg(c["phase"])-raw["twelve_axis_deg"][:8]))<1e-9
    jj=[];aa=[];maps=[]
    for i in range(2):
        J,AA=circle(d,q[i],xyz[i],hip[i],normals[i],R)
        jj.append(J);aa.append(AA)
        M=np.zeros((4,4))
        for j,(phi,theta) in enumerate(q[i]):
            dirs=np.asarray(raw["spherical"]["native_axis_evidence"][i][j]["driver_axis"])
            output=np.array([np.cos(theta),np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi)])
            dtheta=np.array([-np.sin(theta),np.cos(theta)*np.cos(phi),np.cos(theta)*np.sin(phi)])
            den=np.cross(EX,dirs)@output
            slopes=-(dirs@dtheta)/den
            s=slice(2*j,2*j+2)
            M[s,s]=np.linalg.solve(np.c_[np.ones(2),slopes].T,np.eye(2))
        maps.append(M)
    independent=dict(J=np.array(jj),AA=np.array(aa),dec=np.array(maps))
    delta={k:float(np.max(abs(c[k]-independent[k]))) for k in independent}
    assert max(delta.values())<3e-12
    return xyz,hip,R,c,independent,delta


def configure(src,helpers,geometry):
    xyz,hip,body,*_=geometry
    _,_,df,n16,_=helpers
    raw=src["raw"]
    soles=np.asarray(raw["footprint_world"])
    flats=np.asarray(raw["foot_plate_R"])
    ph=np.asarray(raw["geom"]["foot_angles"])
    cub=[]
    for i,s in enumerate("LR"):
        g={k:np.asarray(src["seed"][s][k]) for k in (
            "a","e","o","physical_outward","axis_sign","F","center","L","sole_points")}
        g.update(side=s)
        roll,pitch,yaw=ph[i]
        sig=1-2*i
        assert abs(yaw)<1e-10 and np.max(abs(np.einsum("ij,ij->i",g["a"],g["physical_outward"])-g["axis_sign"]))<1e-12
        rollmat=df.rx(roll)
        R=flats[i]@rollmat@df.ry(pitch)
        E=soles[i]+flats[i]@(Z-rollmat@Z)
        q=np.array([pitch,sig*roll])
        theta=np.deg2rad(raw["cranks"][s]["crank_math_deg"])
        out=np.rad2deg(g["axis_sign"]*theta)
        assert np.max(abs(out-raw["cranks"][s]["physical_deg"]))<1e-9
        U=g["o"]+Rotation.from_rotvec(g["a"]*theta[:,None]).apply(g["e"])
        V,DV=df.points(q,g,s)
        norm=np.linalg.norm(V-U,axis=1)
        assert np.max(abs(norm-g["L"]))<1e-9
        n=(V-U)/norm[:,None]
        B=np.einsum("ij,ij->i",n,np.cross(g["a"],U-g["o"]))
        A=np.einsum("ij,ijk->ik",n,DV)
        Jp=g["axis_sign"][:,None]*A/B[:,None]
        Du=np.cross(g["a"],U-g["o"])[:,:,None]*(A/B[:,None])[:,None,:]
        independent=df.independent(g,q,theta,None)
        j2=g["axis_sign"][:,None]*independent["J"]
        assert np.max(abs(j2-Jp))<1e-12 and np.max(abs(independent["length_residual_m"]))<1e-9
        fc=dict(g=g,k=dict(theta_rad=theta,c_m=U,p_m=V),q=q,R=R,E=E,side=s,yaw_axis_world=R@EZ,
                D_U=Du,D_V=DV,Jp=Jp,Jp_independent=j2)
        def part(name,m,where,host,derivative=None):
            where=np.asarray(where,dtype=float)
            local=R.T@(where-E)
            if derivative is None:
                h=("S","I","CPE").index(host)
                derivative=n16.local_derivative(q,local[None],h,i)[0]
            return dict(name=s+"_"+name,m=float(m),r=where,local=local,D=derivative,host=host)
        raw_cpe=np.asarray(raw["geom"]["frames"][i]["CPE"])
        poses=[(soles[i],flats[i]),(E,flats[i]@rollmat),(xyz[i,3],raw_cpe)]
        old=[]
        for item in src["aa2"]:
            h=HOSTS.index(item["host"])
            origin,rot=poses[h]
            v=np.array(item["offset_mm"])*1e-3
            if i:v*=MIRROR
            old.append(part(item["part"],item["kg"],origin+rot@v,("S","I","CPE")[h]))
        kept=[a for a in old if not a["name"].endswith(("_motor_stator_rotor","_reduction_housing","_driven_flange"))]
        footpart=part("add A sole",.1736,soles[i]+flats[i]@(np.array([-.025,0,-.025])+src["plate_cg_shift"]),"S")
        new=[*kept,footpart]
        for j in range(2):
            v=j+1
            new.append(part(f"驱动{v}",.210,E+R@(g["o"][j]-.008*g["physical_outward"][j]),"CPE"))
            new.append(part(f"曲柄{v}",.020,E+R@((g["o"][j]+U[j])/2),"曲柄",Du[j]/2))
            new.append(part(f"长杆{v}",.040,E+R@((U[j]+V[j])/2),"长杆",(Du[j]+DV[j])/2))
        new.extend((part("支承桥",.080,E+R@((g["center"]+g["F"])/2),"CPE"),
                    part("夹具",.030,E+R@g["F"],"CPE")))
        expected=sum(a["m"] for a in old)+.1736
        assert abs(sum(a["m"] for a in new)-expected)<1e-12
        fc.update(new_parts=new,distal_n16_package_kg=.650,base_parts=old)
        cub.append(fc)
    return cub


def weight_book(src,geometry,feet):
    xyz,hip,body,*_=geometry
    mid=hip.mean(axis=0)
    chassis=mid+body@np.array([0.,0.,.075])
    parts=[dict(name="battery",m=.650,r=chassis,side=None)]
    assert len(src["motor_centers"])==8
    for motor in src["motor_centers"]:
        pos=mid+body@(np.asarray(motor["math_body_center_mm"])*.001)
        parts.append(dict(name=motor["instance"],m=.780,r=pos,side=None))
    rods=[]
    oc,od,ce,dp=src["design"]["lengths"]
    for i,s in enumerate("LR"):
        C,D,P,E,Wc,A=xyz[i]
        pts=[(hip[i]+C)/2,(hip[i]+D)/2,(C+E)/2,(D+P)/2,Wc,A]
        masses=[.52*oc,.52*od,.40*ce,.48*dp,1.,.23]
        table=[dict(name=f"{s}_{tag}",m=m,r=x,side=s) for tag,m,x in zip(("OC","OD","CPE","DP","WM","WA"),masses,pts)]
        rods.append(table)
        parts.extend(table)
        parts.extend(dict(a,side=s) for a in feet[i]["new_parts"])
    rem=15.-fsum(x["m"] for x in parts)
    assert rem>0.
    parts.append(dict(name="remaining_chassis",m=rem,r=chassis,side=None))
    total=fsum(a["m"] for a in parts)
    first=np.array([fsum(a["m"]*a["r"][j] for a in parts) for j in range(3)])
    assert abs(total-15.)<1e-13
    return dict(mass_kg=total,cg=first/total,parts=parts,rods=rods,
                weight_world_origin=np.r_[total*W,np.cross(first,W)])


def sole_grid(src,clipper,mode):
    raw=src["raw"]
    local=[]; area=[]; world=[]; sides=[]
    for i,s in enumerate("LR"):
        sole=np.asarray(raw["footprint_world"][i])
        R=np.asarray(raw["foot_plate_R"][i])
        poly=(np.asarray(raw["material_world"][i])-sole)@R
        xy=poly[:,:2].copy()
        assert np.max(abs(poly[:,2]+.05))<1e-12
        # Working clipping units are mm, as in the frozen HP finite-area grid.
        for x in np.linspace(-147.5,27.5,36):
            for y in np.linspace(-47.5,47.5,20):
                if mode=="C":
                    clipped=(1000.*xy).tolist()
                    for axis,bound,sg in ((0,x-2.5,1),(0,x+2.5,-1),(1,y-2.5,1),(1,y+2.5,-1)):
                        if clipped:clipped=clipper.clip(clipped,axis,bound,sg)
                    a,cm=clipper.area_xy(clipped)
                else:
                    x0,x1=max(x-2.5,-150.),min(x+2.5,-130.)
                    y0,y1=max(y-2.5,-16.),min(y+2.5,16.)
                    a_cut=max(0.,x1-x0)*max(0.,y1-y0)
                    a=25.-a_cut
                    cm=(25.*np.array([x,y])-a_cut*np.array([x0+x1,y0+y1])/2)/a if a else np.array([x,y])
                v=np.r_[cm if a>0. else [x,y],-50.]/1000.
                local.append(v);area.append(a*1e-6);world.append(sole+R@v);sides.append(i)
    area=np.asarray(area);world=np.asarray(world);local=np.asarray(local)
    assert np.max(abs(world[:,2]))<1e-10 and np.count_nonzero(area==0.)==48
    assert abs(fsum(area)-.03472)<1e-12
    return local,world,area,np.array(sides)


def lower_map(diff,i):
    J,AA,dec=(diff[k][i] for k in ("J","AA","dec"))
    return J,AA,dec


def reference_ankle(foot,side):
    R=foot["R"]
    p=foot["q"][0]
    roll_axis=Rotation.from_rotvec(-p*EY).apply(EX)
    roll_center=foot["E"]+R@Rotation.from_rotvec(-p*EY).apply(Z)
    columns=R@np.stack((-EY,-(1-2*side)*roll_axis),axis=1)
    refs=np.stack((foot["E"],roll_center))
    return columns,refs


def assemble(src,helpers,geometry,feet,weight,mode):
    xyz,hip,R,c,d,_=geometry
    _,_,df,n16,clipper=helpers
    local,points,area,sides=sole_grid(src,clipper,mode)
    n=len(area)
    take=c if mode=="C" else d
    equality=np.zeros((6,n*3))
    mapping=np.zeros((12,n*3))
    gravity=np.zeros(12)
    origin=weight["cg"] if mode=="C" else np.zeros(3)
    wrench_maps=[]
    for i in range(2):
        J,AA,dec=lower_map(take,i)
        E=xyz[i,3]
        foot=feet[i]
        ankle_R=foot["R"]
        g_slice=slice(4*i,4*i+4)
        n_slice=slice(8+2*i,10+2*i)
        indices=np.flatnonzero(sides==i)
        if mode=="C":
            columns=np.array([dec@(J[3]+np.cross(AA.T,p-E).T).T for p in points[indices]])
            joint_local=(points[indices]-foot["E"])@ankle_R
            K=n16.local_derivative(foot["q"],joint_local,0,i)
            fold=np.einsum("ab,ibc->iac",ankle_R,K).transpose(2,0,1).reshape(2,-1)
            mapping[n_slice,(indices[:,None]*3+np.arange(3)).ravel()]=np.linalg.solve(foot["Jp"].T,fold)
            mapping[g_slice,(indices[:,None]*3+np.arange(3)).ravel()]=columns.transpose(1,0,2).reshape(4,-1)
            localg=np.array([a["D"].T@(a["m"]*(ankle_R.T@W)) for a in foot["new_parts"]]).sum(axis=0)
            gravity[n_slice]=np.linalg.solve(foot["Jp"].T,localg)
        else:
            z,centers=reference_ankle(foot,i)
            local_J=np.column_stack((np.stack([-z[:,k]@skew(centers[k]) for k in range(2)]),z.T))
            N=np.linalg.solve(foot["Jp_independent"].T,local_J)
            lower_wrench=dec@np.column_stack((J[3].T-AA.T@skew(E),AA.T))
            rhs2=[]
            for part in foot["new_parts"]:
                loc=part["local"]
                host=part["host"]
                F=part["m"]*W
                if host in ("S","I"):
                    vals=np.array([z[:,k]@np.cross(part["r"]-centers[k],F) for k in range(2)])
                    if host=="I":vals[1]=0.
                elif host=="曲柄":
                    j=int(part["name"][-1])-1
                    arm=loc-foot["g"]["o"][j]
                    vals=np.cross(foot["g"]["a"][j],arm)@(ankle_R.T@F)*(
                        foot["Jp_independent"][j]*foot["g"]["axis_sign"][j])
                elif host=="长杆":
                    j=int(part["name"][-1])-1
                    g=foot["g"]
                    # Half at each eye; recompute from the independent homogeneous transport.
                    eye,c0=df.physical_coords(foot["q"],g,foot["k"]["theta_rad"])
                    acol=foot["Jp_independent"][j]*g["axis_sign"][j]
                    uc=np.cross(g["a"][j],c0[j]-g["o"][j])@ankle_R.T
                    vals=acol*(uc@F)/2.+np.array([
                        z[:,k]@np.cross(foot["E"]+ankle_R@eye[j]-centers[k],F)/2. for k in range(2)])
                else:vals=np.zeros(2)
                rhs2.append(vals)
            gravity[n_slice]=np.linalg.solve(foot["Jp_independent"].T,np.sum(rhs2,axis=0))
            for j in indices:
                sl=slice(3*j,3*j+3)
                G_j=np.vstack((np.eye(3),skew(points[j])))
                mapping[g_slice,sl]=lower_wrench@G_j
                mapping[n_slice,sl]=N@G_j
            wrench_maps.append(dict(leg_contact=lower_wrench,ankle_contact=N))
        rodj=((J[0])/2,(J[1])/2,(J[0]+J[3])/2,(J[1]+J[2])/2,J[4],J[5])
        pure_leg=sum((a["m"]*k.T@W for a,k in zip(weight["rods"][i],rodj)),np.zeros(4))
        if mode=="C":
            added=sum((a["m"]*(J[3]+np.cross(AA.T,a["r"]-E).T).T@W for a in foot["new_parts"]),np.zeros(4))
            gravity[g_slice]=dec@(pure_leg+added)
        else:
            distal=sum((np.r_[a["m"]*W,np.cross(a["r"],a["m"]*W)] for a in foot["new_parts"]),np.zeros(6))
            gravity[g_slice]=dec@pure_leg+lower_wrench@distal
    for k,p in enumerate(points):
        equality[:,3*k:3*k+3]=np.vstack((np.eye(3),skew(p-origin)))
    wrench=weight["weight_world_origin"].copy()
    wrench[3:]-=np.cross(origin,wrench[:3])
    return dict(mode=mode,points=points,local=local,area=area,sides=sides,origin=origin,Aeq=equality,b=-wrench,
                motor_map=mapping,gravity=gravity,wrench_maps=wrench_maps,caps=CAPS.copy())
