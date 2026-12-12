"""Exact one-axis overlap widths for same-pose, distinct force allocations."""
from ank_common import *
from ank_report import dirs_of


def main():
    ledger=Ledger("intersection","单轴交集裕量")
    case=book()[PRIMARY]
    records=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for top in TOPO:
            seq=select_archive()[PRIMARY,top][1]
            for frame in (0,16):
                des,sc,feet,st=known_pose(seq[frame],case,top,laws,neutral)
                left=float(seq[frame]["joined_left_N"])
                sets=[]
                for i,amount in enumerate([left,left+12.]):
                    sys=build(st,des,("E","E"),laws)
                    sys=epigraph(sys,sys["force"][0,0,2][None],[amount])
                    values=support(sys,ledger,f"{top}/{frame}/{i}",axis_dirs(QCONT))
                    sets.append(dirs_of(dict(support=values)))
                for key in [LABELS[i] for i in QCONT]:
                    l,r=[g.get(key) for g in sets]
                    if l is None or r is None:
                        records.append(dict(topology=top,frame=frame,axis=key,status="insufficient",loads_N=[left,left+12.]))
                        continue
                    lower=max(l[0],r[0]);upper=min(l[1],r[1]);width=upper-lower
                    records.append(dict(topology=top,frame=frame,axis=key,loads_N=[left,left+12.],
                                        interval_left=l,interval_right=r,overlap_Nm=[lower,upper],
                                        width_Nm=width,status="positive" if width>1e-7
                                        else "empty" if width<-1e-7 else "boundary"))
    tab("同角单轴交集裕量.csv",records)
    print("single-axis intersection",ledger.count,flush=True)


if __name__=="__main__":
    main()