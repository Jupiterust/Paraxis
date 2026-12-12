"""C022 comparison at the existing hardware parameters without refitting."""
from top_model import *
from top_fixed import named_states,air_equilibrium
from top_wheel import force_segment,stow_scan
from ank_events import geometry_event,endpoint_guess
from ank_return import airborne_side

def main():
    ledger=Ledger("mass","C022代表事件")
    info={x["name"]:x for x in n.read_json(HERE/"六概念固定筛选.json")}
    selected=n.read_json(HERE/"筛选分数与连续试案.json")["selected_for_investigation"]
    contrast=[]
    with free_roll_model():
        law,neutral=d.setup()
        for key in selected:
            v=BYNAME[key];p=np.asarray(info[key]["mechanical_parameters"])
            home=np.asarray(info[key]["distance_reference_m"])
            ds,sc,feet,states=named_states(CASES[1],v,law,neutral)
            src=n.select_archive()[CASES[1],v.topology][1]
            result={"hardware":key,"case":CASES[1],"air":[],"wheel":[],"parameter_source":"C021, no refit"}
            for f,z,dx,tag in ((0,.028,0.,"lift"),(8,.085,.025,"swing"),(16,.022,.012,"landing")):
                st=airborne_side(ds,sc,feet,src[f]["body_pose"],z,dx,v.topology,law,neutral)
                if st is None:
                    result["air"].append(dict(event=tag,status="closure"))
                else:
                    result["air"].append(dict(event=tag,**air_equilibrium(st,ds,v,p,home,0,ledger,f"{key}/{tag}")))
            start=states["level"]
            end=endpoint_guess(ds,sc,start)
            for event in ("A_zero","A_5N","W_terminal"):
                st,mode,c=geometry_event(event,ds,sc,start,end,v.topology,law,neutral,ledger,f"{key}/{event}")
                entry=dict(event=event,geometry=c,mode=mode)
                if st is not None and c["status"]=="isolated_geometry":
                    if event=="W_terminal":
                        entry["solution"]=stow_scan(st,ds,v,p,home,ledger,law,"terminal",mode)
                    else:
                        f=0. if event=="A_zero" else 5.
                        k,_=analyze(st,ds,v,p,home,ledger,f"{key}/{event}/exact",law,mode=mode,force_target=(0,2,f))
                        entry["solution"]=k
                result["wheel"].append(entry)
            contrast.append(result)
            print("C022",key,[(x["event"],x["geometry"]["status"]) for x in result["wheel"]],flush=True)
    dump("C022同参数回位与轮式事件.json",contrast)
    print("C022 extra calls",ledger.count,flush=True)

if __name__=="__main__":
    main()