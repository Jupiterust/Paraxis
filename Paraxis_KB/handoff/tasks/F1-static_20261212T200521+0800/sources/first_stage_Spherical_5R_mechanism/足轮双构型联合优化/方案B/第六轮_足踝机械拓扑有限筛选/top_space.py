"""Analytic interface-space proxies, sampled independently of force allocation."""
from top_model import *
from top_fixed import named_states,shape_at
from itertools import combinations


def pt_seg(pts,a,b):
    v=b-a; s=v@v
    if s<1e-13:
        return np.linalg.norm(pts-a,axis=-1)
    return np.linalg.norm(pts-a-np.clip((pts-a)@v/s,0.,1.)[:,None]*v,axis=-1)


def seg_bounds(A,B,ra,rb):
    a,b=A; c,d=B
    p=np.linspace(a,b,45)
    sdf=float(pt_seg(p,c,d).min()-ra-rb)
    return sdf,sdf-np.linalg.norm(b-a)/88.


def cylinder(pts,center,axis,rad,w):
    rel=pts-center
    z=rel@axis
    pair=np.c_[np.linalg.norm(rel-z[:,None]*axis[None,:],axis=1)-rad,abs(z)-w]
    return np.linalg.norm(np.maximum(pair,0),axis=1)+np.minimum(np.max(pair,axis=1),0.)


def shares(st,v,ds):
    out=[]
    xyz=st["st"]["xyz"]
    hip=st["st"]["hip"]
    rows=[]
    for j in range(2):
        O=hip[j];C,D,P,E,W,A=xyz[j]
        legs=dict(OC=(O,C),OD=(O,D),DP=(D,P),CPE=(C,E))
        rows.append(legs)
        if v.basis!="CPE":
            q=anchor_geom(st,v,j)
            # Local attachment overlap is intentional over the first and last
            # 18 mm of the nominal unbracketed guide segment.
            start=q["A"]-.018*q["unit"];end=q["F"]+.018*q["unit"]
            for key,value in legs.items():
                if key==v.basis:continue
                d0,d1=seg_bounds((start,end),value,.005,.007)
                out.append(dict(pair=f"{'LR'[j]}.guide/{key}",sample_signed_mm=1000*d0,lower_bound_mm=1000*d1))
            normal=st["st"]["gg"]["norm"][0][j]
            for k,r,hw in (("W",ds.radius,.014),("A",ds.aux_radius,.020)):
                sdf=cylinder(np.linspace(start,end,45),W if k=="W" else A,normal,r,hw)-.005
                out.append(dict(pair=f"{'LR'[j]}.guide/{k}",sample_signed_mm=1000.*sdf.min(),
                                lower_bound_mm=1000.*(sdf.min()-np.linalg.norm(start-end)/88.)))
        for key,ka,kb in (("OC/CPE","OC","CPE"),("OD/DP","OD","DP"),("DP/CPE","DP","CPE")):
            aa=np.array(legs[ka]);bb=np.array(legs[kb])
            aa=aa*.92+aa[::-1]*.08
            bb=bb*.92+bb[::-1]*.08
            r1,r2=seg_bounds(aa,bb,.007,.007)
            out.append(dict(pair=f"{'LR'[j]}.{key}",sample_signed_mm=1000*r1,lower_bound_mm=1000*r2))
    for ka,A in rows[0].items():
        for kb,B in rows[1].items():
            g,h=seg_bounds(A,B,.007,.007)
            out.append(dict(pair=f"L.{ka}/R.{kb}",sample_signed_mm=1000*g,lower_bound_mm=1000*h))
    return out


def main():
    raw=n.read_json(HERE/"十七节点连续配载复验.json")
    w=n.readl(HERE/"切换独立分项.jsonl")
    results=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for x in w:
            v=BYNAME[x["name"]]
            ds,sc,feet,sts=named_states(CASES[0],v,laws,neutral)
            group=[r for r in raw if r["hardware"]==v.name]
            last=max(group,key=lambda r:(r["joined_nodes"],-(r["last_L_N"] if r["last_L_N"] is not None else 1e3)))
            r0=last["frames"][:last["joined_nodes"]]
            for f in r0:
                st=n.pose_state(ds,sc,feet,f["pose"],v.topology,laws,neutral)
                for p in shares(st,v,ds):
                    results.append(dict(name=v.name,phase="unloading",configuration=last["label"],i=f["step"],**p))
            for event,tag in (("A5_stow","A_5N"),("terminal","W_terminal")):
                st=sts[tag]
                for f in x["sample"][event]["sole_pitch_sweep"]:
                    if f["subsample"]%2:continue
                    j="LR".index(f["side"])
                    k=shape_at(st,np.deg2rad(f["angles_deg"]),j)
                    for p in shares(k,v,ds):
                        results.append(dict(name=v.name,phase=event,configuration=f["side"],i=f["subsample"],**p))
    for r in results:
        r["model"]="Analytic segment/capsule and finite wheel proxy, 5/7 mm assumed radii. No actual anchors, frame or fork geometry."
    table("邻接扫掠与参考支链空间代理.csv",results)
    print("additional pair proxy rows",len(results),flush=True)


if __name__=="__main__":
    main()