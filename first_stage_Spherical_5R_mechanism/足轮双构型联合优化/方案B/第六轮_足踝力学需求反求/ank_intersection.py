"""Same-angle intersection and identical law LP tests on named pressure contacts."""
from ank_common import *
from itertools import combinations


def matrix_with_links(systems,system_rows,extras,extra_ub):
    n=np.r_[0,np.cumsum([len(s["bounds"]) for s in systems])]
    joint=m.independent(systems)
    rhs=[]
    mat=[]
    weights=len(extras)
    for i,vec,ext,b in system_rows:
        row=sparse.lil_matrix((1,n[-1]+weights))
        if i is not None: row[0,n[i]:n[i+1]]=vec
        row[0,n[-1]:]=ext
        mat.append(row.tocsr()); rhs.append(b)
    E=sparse.hstack([joint["eq"],sparse.csr_matrix((joint["eq"].shape[0],weights))],format="csr")
    V=sparse.hstack([joint["ub"],sparse.csr_matrix((joint["ub"].shape[0],weights))],format="csr")
    if mat:
        V=sparse.vstack([V,*mat],format="csr")
    for r,b in extra_ub:
        V=sparse.vstack([V,sparse.csr_matrix(np.r_[np.zeros(n[-1]),r][None])],format="csr")
        rhs.append(b)
    return dict(obj=np.r_[np.zeros(n[-1]+weights-1),1.],eq=E,b=joint["b"],ub=V,u=np.r_[joint["u"],rhs],
                bounds=[*joint["bounds"],*extras]), n


def same_angles(systems,indices,ledger,key):
    # unknown common moment(s) and extra loss beyond the existing 0.020 band.
    n=len(indices)
    rows=[]
    for i,s in enumerate(systems):
        for j,k in enumerate(indices):
            a=np.zeros(n+1); a[j]=-1.; a[-1]=-1.
            b=-a; b[-1]=-1.
            rows += [(i,s["qF"][k],a,ROLL_BAND-s["q"][k]),
                     (i,-s["qF"][k],b,ROLL_BAND+s["q"][k])]
    mat,off=matrix_with_links(systems,rows,[(None,None)]*n+[(0.,None)],[])
    fit=ledger.lp(key,mat,seconds=10)
    if not fit.success: return dict(solver_status=int(fit.status),message=str(fit.message))
    x=fit.x[off[-1]:]
    return dict(solver_status=0,axes=[LABELS[k] for k in indices],
                common_point_Nm=x[:-1],extra_loss_Nm=float(x[-1]),
                classification="empty_at_tested_axis_tolerance" if x[-1]>1e-6 else "sample_common_point",
                phase_witness=[metrics(s,type("Fit",(),dict(success=True,x=fit.x[off[i]:off[i+1]]))())
                               for i,s in enumerate(systems)])


def shared_law(phases,ledger,key,*,coupled=False,air_targets=(),shared_hardware=False):
    # Q = b - K a, angles in radians. K PSD if both off-diagonal
    # entries are equal. Coupled formulation uses a diagonally dominant
    # subset of PSD with |cross| <= both diagonal stiffness values.
    block=5 if coupled else 4
    legs=1 if shared_hardware else 2
    width=block*legs+1
    bounds=[]
    for i in range(legs):
        bounds.extend([(None,None),(None,None),(0.,None),(0.,None)])
        if coupled: bounds.append((None,None))
    bounds.append((0.,None))
    rows=[]
    additional=[]
    def vars(leg,axis,angle):
        q=np.zeros(width)
        o=(0 if shared_hardware else leg)*block
        q[o+axis]=1
        q[o+axis+2]=-angle[axis]
        if coupled: q[o+4]=-angle[1-axis]
        return q
    if coupled:
        for i in range(legs):
            for r in (2,3):
                for s in (-1,1):
                    a=np.zeros(width); a[5*i+r]=-1.; a[5*i+4]=s
                    additional.append((a,0.))
    for i,(sys,angles,_) in enumerate(phases):
        for j in range(2):
            for ax in range(2):
                a=vars(j,ax,angles[j])
                A=-a; A[-1]=-1.
                B=a.copy(); B[-1]=-1.
                k=3*j+ax
                rows.extend(((i,sys["qF"][k],A,ROLL_BAND-sys["q"][k]),
                             (i,-sys["qF"][k],B,ROLL_BAND+sys["q"][k])))
    for j,angles,q,name in air_targets:
        for ax in range(2):
            A=vars(j,ax,angles); A[-1]=-1.
            B=-A; B[-1]=-1.
            additional.extend(((A,q[ax]+ROLL_BAND),(B,-q[ax]+ROLL_BAND)))
    systems=[p[0] for p in phases]
    system,offsets=matrix_with_links(systems,rows,bounds,additional)
    fit=ledger.lp(key,system,seconds=25)
    result=dict(status=int(fit.status),message=str(fit.message),
                phase_sources=[p[2] for p in phases],targets=[p[3] for p in air_targets],
                coupled_diagonal_dominant=coupled,shared_hardware=shared_hardware)
    if fit.success:
        result.update(extra_loss_Nm=float(fit.x[-1]),coefficients=fit.x[offsets[-1]:-1],
                      witnesses=[metrics(s,type("Fit",(),dict(success=True,x=fit.x[offsets[i]:offsets[i+1]]))())
                                 for i,s in enumerate(systems)])
    return result


def main():
    b=book()
    records=readl(HERE/"水平与俯仰站立联合可行集.jsonl")
    states=select_archive()
    ledger=Ledger("intersection","同角与固定规律")
    laws,neutral=d.setup()
    air=readl(HERE/"零载回位逐姿态.jsonl")
    for name in (PRIMARY,"C022_300_300","H4008_400_400","N0372_400_400"):
        for top in TOPO:
            design,sc,feet=a.from_case(b[name])
            initial=pose_state(design,sc,feet,[0.,0.,0.,0.,0.,.8],top,laws,neutral)
            phase_list=[(build(initial,design,("E","E"),laws,targets=[(0,0,5.),(1,0,5.)]),
                         initial["angles"][:,:2],"horizontal_E0")]
            seq=states[name,top][1]
            ids=(0,4,8,12,16) if name==PRIMARY else (0,8,16)
            for frame in ids:
                _,_,_,st=known_pose(seq[frame],b[name],top,laws,neutral)
                phase_list.append((build(st,design,("E","E"),laws),st["angles"][:,:2],f"unload/{frame}"))
            for ref in ("C2_remote","local_CPE"):
                if ref=="local_CPE":
                    if name!=PRIMARY:continue
                    new=[]
                    for idx,(sys,angles,origin) in enumerate(phase_list):
                        st=initial if idx==0 else known_pose(seq[ids[idx-1]],b[name],top,laws,neutral)[3]
                        new.append((build(st,design,("E","E"),laws,reference=ref,
                            targets=[(0,0,5.),(1,0,5.)] if idx==0 else []),angles,origin))
                else:new=phase_list
                at=[(0 if z["leg"]=="L" else 1,np.deg2rad(z["angles_deg"]),z["gravity_axis_Nm"],
                     f"air/{z['frame']}/{z['leg']}") for z in air if (z["case"],z["topology"])==(name,top)
                     and z["locally_restoring"] and z["flight_allowed"]]
                for coupled in (False,True):
                    for include in (False,True):
                        val=shared_law(new,ledger,f"{name}/{top}/{ref}/{coupled}/{include}",
                                       coupled=coupled,air_targets=at if include else ())
                        stream("固定弹性规律回代.jsonl",dict(case=name,topology=top,reference=ref,
                           air_included=include,air_usable_count=len(at),**val))
            if name!=PRIMARY:continue
            # Same angles under deliberately different right/left load shares.
            # The posture and both ankle origins are identical between the two LPs.
            for i in (0,4,8,12,16):
                _,_,_,st=known_pose(seq[i],b[name],top,laws,neutral)
                F=float(seq[i]["joined_left_N"])
                target=[F,min(T0-5.,F+12.)]
                sims=[]
                for load_n in target:
                    s=build(st,design,("E","E"),laws)
                    s=epigraph(s,s["force"][0,0,2][None],[load_n])
                    sims.append(s)
                solo=[ledger.lp(f"{top}/{i}/separate/{k}",s) for k,s in enumerate(sims)]
                outcomes=[]
                if all(x.success for x in solo):
                    for indices in ((0,),(1,),(3,),(4,),(0,1),(3,4),(0,1,3,4)):
                        outcomes.append(same_angles(sims,indices,ledger,f"{top}/{i}/{indices}"))
                stream("同角可行集交集.jsonl",dict(case=name,topology=top,frame=i,
                    angles_deg=np.rad2deg(st["angles"]),load_N=target,
                    independent_LP_status=[int(t.status) for t in solo],results=outcomes,
                    exact_pose=True,angle_tol_deg=0.,evidence="constructed alternative load at one identical pose"))
            compare=[(i,z[1]) for i,z in enumerate(phase_list)]
            candidates=[]
            for (i,x),(j,y) in combinations(compare,2):
                for leg in (0,1):
                    dv=abs(np.rad2deg(x[leg]-y[leg]))
                    if np.any(dv<=.25):
                        candidates.append(dict(a=phase_list[i][2],b=phase_list[j][2],leg="LR"[leg],
                            separation_deg=dv,independent_match=(dv<=.25),joint_match=bool(max(dv)<=.25),
                            note="candidate matches only; no exact angle retargeting or incompatibility attributed"))
            for item in candidates: stream("跨帧角度匹配候选.jsonl",dict(case=name,topology=top,**item))
    print("intersection",ledger.count,flush=True)


if __name__=="__main__":
    with free_roll_model():
        main()