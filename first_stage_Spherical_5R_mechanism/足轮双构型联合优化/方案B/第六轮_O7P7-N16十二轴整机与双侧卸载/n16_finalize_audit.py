"""Audit strict physical mirroring and seal original inputs after the final call."""
import hashlib
import numpy as np
import n16_model as m
import n16_run as r
from n16_stages import result,field

def finalize():
    root=m.OUT
    original=m.read(root/"A0_签批附录34项指纹.json")
    refs=m.read(root/"A0_传递依赖指纹.json")
    files={int(z["id"]):m.Path(z["path"]) for z in original["appendix"]}
    ctx=m.configuration(files)
    lr=np.asarray([5,4,7,6,1,0,3,2,10,11,8,9])
    s=np.r_[np.ones(8),-np.ones(4)]
    points,area=m.hp.CELLDATA["HPT_slot32"]
    mirror=np.array([np.argmin(np.linalg.norm(points-v@m.MIRROR,axis=1)) for v in points])
    assert len(set(mirror))==720 and np.max(abs(points[mirror]-points@m.MIRROR))<1e-12
    result_rows=[]
    for i in (0,63,64,65,80):
        examples=[]
        for sd in "LR":
            p=data_for(root,i,sd)
            candidate=next(e for e in p if e["index"]==i and e["passed"])
            examples.append(result(candidate["key"]))
        lft,rgt=examples
        u,v=[r.problem(ctx,sd,i,pose=np.array(k["pose"]),normal=k["normal_target"],space=False)[0]
             for sd,k in zip("LR",examples)]
        a=field(lft)
        b=(a.reshape(2,720,3)[::-1][:,mirror]@m.MIRROR).reshape(1440,3)
        def replay(w,x):
            return m.evaluate(w,np.r_[x[w["cell"]].ravel(),0.])
        x,y=replay(u,a),replay(v,b)
        tau=float(np.max(abs(x["torque"][lr]*s-y["torque"])))
        states=[]
        for j in range(2):
            P,Q=x["support"][j],y["support"][1-j]
            tx,ty=np.array(P["R_comp_to_world"]),np.array(Q["R_comp_to_world"])
            for ref in ("O_on_support","F_on_CPE","E_on_CPE"):
                A,V=np.asarray(P[ref]).reshape(-1,2,3),np.asarray(Q[ref]).reshape(-1,2,3)
                error_f=np.max(abs((A[:,0,:]@tx.T)@m.MIRROR-V[:,0,:]@ty.T))
                err_m=np.max(abs(-(A[:,1,:]@tx.T)@m.MIRROR-V[:,1,:]@ty.T))
                states.append(dict(L_or_R="LR"[j],ref=ref,force_N=error_f,moment_Nm=err_m))
        row=dict(frame=i,grid="左方向实际格力按物理镜像转移到右方向同姿，仅用于映射比对",
                 left=lft["token"],right=rgt["token"],max_torque_diff_Nm=tau,left_pass=x["pass_"],right_pass=y["pass_"],
                 world_wrench=states,left_float=x["floating"],right_float=y["floating"],
                 material_cell_count=int(sum(area>0)),normal_left=x["force_world_by_contact_role"][:,0,2],
                 normal_right=y["force_world_by_contact_role"][:,0,2])
        row["pass"]=bool(tau<=1e-6 and x["pass_"] and y["pass_"] and
            all(z["force_N"]<=1e-5 and z["moment_Nm"]<=1e-6 for z in states))
        result_rows.append(row)
    m.save("D_固定格力严格镜像核对.json",result_rows)
    db={x["path"]:x["fingerprint"] for x in refs}
    db.update({z["path"]:z["expected"] for z in original["appendix"]})
    db[original["task"]]=original["sha256"]
    state=[]
    for path,expected in sorted(db.items()):
        found=hashlib.sha256(m.Path(path).read_bytes()).hexdigest().upper()
        state.append(dict(path=path,expected=expected,actual=found,match=bool(found==expected)))
    m.save("原件执行后SHA256回验.json",state)
    if not all(z["match"] for z in state):
        raise RuntimeError("Original input drift")
    print("mirrored fixed grid",[(z["frame"],z["pass"],z["max_torque_diff_Nm"]) for z in result_rows])
    print("originals verified",len(state))

def data_for(root,i,sd):
    name="B" if i<=64 else "C"
    return m.read(root/f"{name}_{sd}_覆盖与相邻格力.json")

if __name__=="__main__":
    finalize()
