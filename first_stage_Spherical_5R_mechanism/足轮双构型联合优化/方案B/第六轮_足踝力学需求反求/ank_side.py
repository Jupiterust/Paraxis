"""Compare the other load direction with installed axes kept on their physical sides."""
from ank_common import *


def main():
    ledger=Ledger("verify","左足诊断")
    case=book()[PRIMARY]
    des,sc,feet=a.from_case(case)
    results=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for top in TOPO:
            prior=select_archive()[PRIMARY,top][1]
            for k in (0,8,16):
                body=np.array(prior[k]["body_pose"])*[1,-1,-1,1,-1,1]
                st=pose_state(des,sc,feet,body,top,laws,neutral)
                status=strict_geometry(st)
                if status:
                    results.append(dict(topology=top,frame=k,status=status))
                    continue
                sys=build(st,des,("E","E"),laws,targets=[(1,0,0.)] if k==16 else [])
                if sys is None:continue
                c=sys["force"][1,0,2]
                opt=ledger.lp(f"{top}/{k}/inverse",sys,c)
                check=fit_legacy(sys,st,laws)
                fixed=ledger.lp(f"{top}/{k}/C2",check,c)
                row=dict(topology=top,frame=k,**frame_data(st),strict_zero_requested=k==16,
                         result_inverse=metrics(sys,opt),status_C2=metrics(check,fixed),
                         evidence="Reflected body-pose initial guess; no mirrored spring constants or native mechanical proof.")
                results.append(row)
    dump("C021左足承载固定姿态诊断.json",results)
    tab("C021左足承载固定姿态诊断.csv",results)
    print("left side calls",ledger.count,flush=True)


if __name__=="__main__":
    main()