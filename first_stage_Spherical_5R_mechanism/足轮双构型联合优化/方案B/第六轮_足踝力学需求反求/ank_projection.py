"""Project unlike loaded poses onto a common actual ankle angle for independent checks."""
from ank_common import *
from ank_intersection import same_angles


def main():
    ledger=Ledger("intersection","同角异构型投影")
    cfg=book()[PRIMARY]
    design,sc,feet=a.from_case(cfg)
    with free_roll_model():
        laws,neutral=d.setup()
        for top in TOPO:
            nodes=select_archive()[PRIMARY,top][1]
            home=pose_state(design,sc,feet,[0.,0.,0.,0.,0.,.8],top,laws,neutral)
            for leg,at in ((0,4),(1,8)):
                start=np.array(nodes[at]["body_pose"])
                for kinds in ((0,),(1,),(0,1)):
                    target=home["angles"][leg,list(kinds)]
                    scale=np.array([.04,.05,.15,.1,.1,.06])
                    def residual(p):
                        st=pose_state(design,sc,feet,p,top,laws,neutral)
                        if st is None: return np.r_[np.full(len(kinds),10.),np.ones(6)]
                        return np.r_[320.*(st["angles"][leg,list(kinds)]-target),.025*(p-start)/scale]
                    fit=ledger.run("same_angle_projection",f"{top}/{leg}/{kinds}",least_squares,residual,start,
                                    bounds=np.array(d.POSE_BOUNDS).T,
                                    max_nfev=28,gtol=2e-10,ftol=2e-10,xtol=2e-10)
                    st=pose_state(design,sc,feet,fit.x,top,laws,neutral)
                    row=dict(topology=top,leg="LR"[leg],axes=[LABELS[3*leg+i] for i in kinds],
                        source_frame=at,projected_body=fit.x,source_body=start,
                        expected_angles_deg=np.rad2deg(target),
                        condition="two equal-angle resident systems, one with prescribed historical partial load",
                        geometry=strict_geometry(st))
                    if st is None or row["geometry"]:
                        stream("同角异构型投影.jsonl",row);continue
                    found=st["angles"][leg,list(kinds)]
                    calc=np.rad2deg(found)
                    row.update(actual_angles_deg=calc,max_angle_error_deg=float(np.max(abs(calc-np.rad2deg(target)))))
                    if row["max_angle_error_deg"]>0.002:
                        stream("同角异构型投影.jsonl",row);continue
                    E=build(home,design,("E","E"),laws,targets=[(0,0,5.),(1,0,5.)])
                    R=build(st,design,("E","E"),laws)
                    R=epigraph(R,R["force"][0,0,2][None],[nodes[at]["joined_left_N"]])
                    p=ledger.lp(f"{top}/{leg}/{kinds}/first",E)
                    q=ledger.lp(f"{top}/{leg}/{kinds}/second",R)
                    row["phase_status"]=[int(p.status),int(q.status)]
                    if p.success and q.success:
                        row["intersection"]=same_angles([E,R],tuple(3*leg+k for k in kinds),ledger,
                                                         f"{top}/{leg}/{kinds}/intersection")
                    stream("同角异构型投影.jsonl",row)
    print("same angle projection",ledger.count,flush=True)


if __name__=="__main__":
    main()