"""Wheel-contact trials, signed clearance evidence, and a held-stop test."""
from top_model import *
from top_fixed import named_states,shape_at,clearances,air_equilibrium


def strict_thresholds(mode,event):
    if event=="terminal":
        return [(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)]
    return []


def relocate(st,x,des,sc,v,laws,neutral):
    return forward_state(des,sc,np.asarray(x),v.topology,laws,neutral)


def stow_scan(st,ds,v,k,home,ledger,laws,key,mode):
    tests=[]
    free=[]
    feet=[j for j,tag in enumerate(mode) if "E" not in tag]
    start=st["angles"].copy()
    end=st["angles"].copy()
    for j in feet:
        result=air_equilibrium(st,ds,v,k,home,j,ledger,f"{v.name}/{key}/free{j}")
        free.append(dict(side="LR"[j],**result))
        end[j,:2]=np.deg2rad(result["angles_deg"][:2])
    proposed=[("reference",start),("free_equilibrium",end)]
    if v.stop_deg is not None:
        parked=end.copy()
        for j in feet: parked[j,1]=np.deg2rad(v.stop_deg)
        proposed.append(("declared_stop",parked))
    for label,angles in proposed:
        vv=st
        for j in feet:vv=shape_at(vv,angles[j],j)
        target=strict_thresholds(mode,key)
        f,_=analyze(vv,ds,v,k,home,ledger,f"{v.name}/{key}/{label}",laws,
                    mode=mode,targets=target,ideal_stop=True)
        tests.append(dict(state=label,angles_deg=np.rad2deg(vv["angles"]),pressure=f,
                          clearance=[dict(side="LR"[j],**clearances(vv,ds,j)) for j in feet]))
    spans=[]
    for j in feet:
        ranges=np.linspace(start[j,1],end[j,1],17)
        for i,p in enumerate(ranges):
            a=start[j].copy();a[1]=p
            v0=shape_at(st,a,j)
            spans.append(dict(side="LR"[j],subsample=i,angles_deg=np.rad2deg(a),**clearances(v0,ds,j),
                              scope="fixed-upper-structure pitch sweep; block plate and wheel external dimensions"))
    return dict(tests=tests,free_equilibria=free,sole_pitch_sweep=spans)


def force_segment(st,des,v,k,home,ledger,laws,name,mode):
    rows=[]
    for i,x in enumerate(np.linspace(0.,5.,11)):
        state,_=analyze(st,des,v,k,home,ledger,f"{v.name}/{name}/A_exact_{i}",laws,mode=mode,
                        force_target=(0,2,float(x)),ideal_stop=True)
        rows.append(dict(node=i,command_N=float(x),**state))
    good=[r for r in rows if r["status"]==0]
    linked=False
    force_jump=None
    if len(good)==len(rows):
        dif=np.diff([r["forces_N"] for r in rows],axis=0)
        force_jump=float(abs(dif).max())
        linked=force_jump<=220*.05
    sys,_,_=pressure_system(st,des,v,laws,mode)
    eq=None
    if sys is not None:
        q,_=analyze(st,des,v,k,home,ledger,f"{v.name}/{name}/min_A",laws,mode=mode,
                   objective=sys["force"][0,2,2],ideal_stop=True)
        eq=q
    return dict(exact_rows=rows,geometry_fixed=True,passes_all_exact=len(good)==len(rows),forces_rate_witness=linked,
                largest_step_force_N=force_jump,minimum_at_this_pose=eq,
                note="One fixed pose only. An accepted 0–5 N ramp here would still require connected pose approach.")
    

def wheel():
    ledger=Ledger("wheel","切换与收纳")
    summary=n.read_json(HERE/"筛选分数与连续试案.json")
    fixed=n.read_json(HERE/"六概念固定筛选.json")
    with free_roll_model():
        laws,neutral=d.setup()
        for name in summary["selected_for_investigation"]:
            info=next(x for x in fixed if x["name"]==name)
            v=BYNAME[name]
            des,sc,feet,states=named_states(CASES[0],v,laws,neutral)
            k=np.asarray(info["mechanical_parameters"]);home=np.asarray(info["distance_reference_m"])
            earlier=states["A_zero"]
            later=states["A_5N"]
            stop=states["W_terminal"]
            r={}
            r["zero"]=force_segment(earlier,des,v,k,home,ledger,laws,"A_zero",("EWA","E"))
            r["five"]=force_segment(later,des,v,k,home,ledger,laws,"A_5N",("WA","E"))
            r["A5_stow"]=stow_scan(later,des,v,k,home,ledger,laws,"first_positive",("WA","E"))
            r["terminal"]=stow_scan(stop,des,v,k,home,ledger,laws,"terminal",("WA","WA"))
            data=dict(name=name,sample=r,forward_sequence="independent isolated poses; no connected verified contact ramp",
                      reverse="isolated inverse order of events only",
                      plate_and_wheel_proxies="negative signed sampled distance is a locating overlap proxy",
                      close_threshold_mm=.05)
            append("切换独立分项.jsonl",data)
            print("wheel",name,[sum(j["status"]==0 for j in r[z]["exact_rows"]) for z in ("zero","five")],
                  [(x["state"],x["pressure"]["status"]) for x in r["terminal"]["tests"]],flush=True)
    print("wheel calls",ledger.count,flush=True)


if __name__=="__main__":
    wheel()