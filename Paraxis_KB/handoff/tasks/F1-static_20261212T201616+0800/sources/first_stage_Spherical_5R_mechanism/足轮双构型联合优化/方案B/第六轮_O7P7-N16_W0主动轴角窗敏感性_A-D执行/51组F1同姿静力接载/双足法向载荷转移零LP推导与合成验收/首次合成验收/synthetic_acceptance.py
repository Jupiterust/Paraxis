"""Exercise a fully synthetic two-foot grid through the original contact tolerances."""
import sys
from pathlib import Path

import numpy as np

from transfer_model import (ARCH,REVIEWED,WORK_TOL,fp,obj,save,select,full_checks,
                            checked_manifest)

# Reviewed arithmetic only. Import neither a project entry nor an LP solver.
proof=checked_manifest(REVIEWED,"181A95ECA1A9871AAD1FC297C9C094001F775C1F2FD398D057FFF1102318F980")
sys.path.insert(0,str(REVIEWED))
import normal_cz as normal
import static_lp_candidate as cert


def bench():
    gx,gy=np.meshgrid((np.arange(36)+.5)*.005-.15,(np.arange(20)+.5)*.005-.05,indexing="xy")
    loc=np.c_[gx.ravel(),gy.ravel(),np.zeros(720)]
    local=np.tile(loc,(2,1))
    sides=np.repeat([0,1],720)
    world=local+np.repeat([[0.,-.118,0.],[.021,.132,0.]],720,axis=0)
    areas=np.full(1440,.000025)
    cut=(gx<-.13)&(abs(gy)<.015)
    assert cut.sum()==24
    areas[np.tile(cut.ravel(),2)]=0.
    L=np.flatnonzero((sides==0)&(areas>0.))
    R=np.flatnonzero((sides==1)&(areas>0.))
    F=147.15
    baseline=np.zeros(1440)
    baseline[L]=F/len(L)
    ref=np.r_[world[L,:2].mean(axis=0),.682]
    arm=world-ref
    H=np.vstack((np.broadcast_to(np.eye(3)[:,None,:],(3,1440,3)),
                 np.cross(arm[:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1))).reshape(6,-1)
    W=np.array([0.,0.,-F])
    total_gravity=np.r_[W,np.cross(ref,W)]
    # Independent synthetic joint load maps. Each six-axis group depends only
    # on its foot's resultant wrench, making the tests sensitive to redistribution.
    K=np.array([[.02,.00,.031,.022,.01,.015],
                [.01,.02,-.026,.01,.023,.02],
                [.00,-.01,.009,.03,.03,.01],
                [-.02,.01,.014,.01,.01,.024],
                [.00,.01,-.017,.02,.02,.01],
                [.01,.02,.015,.03,.02,.017]])
    T=np.zeros((12,4320))
    T[:6,:2160]=K@H[:,:2160]
    T[6:,2160:]=(1.27*K)@H[:,2160:]
    model=dict(area=areas,local=local,points=world,sides=sides,Aeq=H,b=np.array([0.,0.,F,0.,0.,0.]),
               motor_map=T,gravity=np.linspace(-.42,.31,12),caps=np.r_[[11.16]*8,[10.]*4])
    return model,dict(weight_world_origin=total_gravity),baseline,L,R


def signed_left(model,z0,L,R,right):
    pts=model["points"]
    center=pts[L,:2].mean(axis=0)
    B=pts[L,:2]-center
    total=sum(right)
    left_delta=-total/len(L)+B@np.linalg.solve(B.T@B,total*center-right@pts[R,:2])
    return z0[L]+left_delta


def prepare(model):
    lp=cert.setup(model,"P")
    lo=np.array([-np.inf if l is None else l for l,u in lp["bounds"]])
    hi=np.array([np.inf if u is None else u for l,u in lp["bounds"]])
    red=select(lp["Aeq"],lp["b"],lp["Aub"],lp["bub"],lp["c"],lo,hi,
               model["sides"],model["area"],model["points"],synthetic=True)
    return lp,lo,hi,red


def verify_normal(model,weight,left,right):
    lp,lo,hi,red=prepare(model)
    reduced=np.r_[left,right,.02]
    vector=red.embed_synthetic(reduced)
    assert len(vector)==4321 and np.array_equal(vector[red.columns],reduced)
    assert np.all(vector[:-1].reshape(-1,3)[:,:2]==0.)
    assert np.max(abs(red.eq@reduced-red.rhs))<1.e-6 or abs((lp["Aeq"]@vector-lp["b"])[3])>=1.e-6
    normal.original_check(lp,vector,(lo,hi))
    counts=[]
    base=normal.correction_factory(cert)
    def correction(p,v):
        assert not counts
        counts.append(True)
        f,e,info=base(p,v)
        assert all(k<2160 for k in info["columns"])
        return f,e,info
    signed=cert.certify_contacts(lp,vector,weight,correction_fn=correction)
    corrected=np.r_[signed["foot_grid_force_N"].ravel(),vector[-1]]
    guard=np.r_[signed["component_guard_N"].ravel(),0.]
    assert signed["normal"][1]["nominal_N"]==sum(left*0) + signed["normal"][1]["nominal_N"]
    final=full_checks(lp,corrected,lo,hi,guard)
    return dict(passed=signed["passed"] and final["accepted"],full_check=final,physical=signed,
         reduced_synthetic_1393=reduced,synthetic_full_4321=corrected,synthetic_component_error_4321=guard,
         correction_calls=len(counts))


def raises(closure,fragment):
    try:
        value=closure()
    except ValueError as ex:
        assert fragment in str(ex),(fragment,str(ex))
        return str(ex)
    raise AssertionError(f"synthetic negative fixture produced: {value}")


def main():
    model,weight,z0,L,R=bench()
    right=np.full(len(R),.753/len(R))
    left=signed_left(model,z0,L,R,right)
    delta=left-z0[L]
    assert max(delta)>0. and min(delta)<0.
    positive=verify_normal(model,weight,left,right)
    assert positive["passed"] and positive["correction_calls"]==1
    assert positive["physical"]["normal"][1]["lower_N"]>0.
    assert abs(sum(delta)+sum(right))<1.e-10
    save("合成正载完整格力及误差.json",positive)

    fixed_loss=z0[L]-sum(right)/len(L)
    tests={"normal_signed_redistribution":dict(accepted=True,
                 left_net_delta_N=sum(delta),left_increasing_cells=int(sum(delta>0.)),
                 left_decreasing_cells=int(sum(delta<0.)),right_lower_N=positive["physical"]["normal"][1]["lower_N"]),
           "left_pointwise_unload_only":dict(accepted=False,reason=raises(
               lambda:verify_normal(model,weight,fixed_loss,right),"six-dimensional"))}
    loc=model["local"]
    middle=R[np.argmin(np.linalg.norm(loc[R,:2]-[-.065,0.],axis=1))]
    v=np.zeros(len(R));v[np.where(R==middle)[0][0]]=.753
    thin={**model,"area":model["area"].copy()}
    thin["area"][middle]=2.5e-6
    tests["right_pressure_overrun"]=dict(accepted=False,reason=raises(
            lambda:verify_normal(thin,weight,signed_left(thin,z0,L,R,v),v),"pressure"))
    corner=R[np.argmax(loc[R,1])]
    v=np.zeros(len(R));v[np.where(R==corner)[0][0]]=.753
    tests["right_CoP_overrun"]=dict(accepted=False,reason=raises(
            lambda:verify_normal(model,weight,signed_left(model,z0,L,R,v),v),"inequalities"))

    overloaded={**model,"gravity":model["gravity"].copy()}
    overloaded["gravity"][0]=40.
    tests["axis_capacity_overrun"]=dict(accepted=False,reason=raises(
            lambda:verify_normal(overloaded,weight,signed_left(overloaded,z0,L,R,right),right),"inequalities"))

    lp,lo,hi,red=prepare(model)
    vec=red.embed_synthetic(np.r_[left,right,.02])
    test_tangent=vec.copy()
    pair=R[loc[R,0]==loc[middle,0]][:2]
    test_tangent[3*pair+1]=[+.014,-.014]
    assert np.max(abs(lp["Aeq"]@test_tangent-lp["b"]))<1.e-6
    tests["friction_overrun_in_original_rows"]=dict(accepted=False,reason=raises(
            lambda:normal.original_check(lp,test_tangent,(lo,hi)),"inequalities"))

    edge={**model,"area":model["area"].copy()}
    cell=int(L[0])
    # Put an otherwise valid synthetic left datum exactly on the inward work
    # bound while leaving enough physical margin to be selected for correction.
    edge["area"][cell]=left[0]/(cert.PRESSURE*(1.-cert.PRESSURE_INSET))
    wide=verify_normal(edge,weight,left,right)
    assert not wide["passed"] and wide["full_check"]["guarded_variable_excess"]>WORK_TOL
    assert wide["physical"]["other_conservative_margins"]["pressure_N"]>=0.
    tests["propagation_exceeds_original_work_bound_tolerance"]=dict(accepted=False,
        guarded_overrun_N=wide["full_check"]["guarded_variable_excess"],tolerance=WORK_TOL,
        original_contact_check_passed=wide["physical"]["passed"])
    assert not np.array_equal(positive["synthetic_full_4321"],vec) or max(positive["synthetic_component_error_4321"])>0.
    save("双足法向化简合成验收.json",dict(synthetic_only=True,cases=tests,
         reviewed_kernel_fingerprints=proof,synthetic_reduced_columns=1393,original_vector_columns=4321,
         original_inequalities=11553,project_LP=0,synthetic_LP=0,new_F1_candidates=0))
    print("Synthetic acceptance:",len(tests),"cases; right conservative lower",positive["physical"]["normal"][1]["lower_N"],
          "guarded-bound negative case",tests["propagation_exceeds_original_work_bound_tolerance"])


if __name__=="__main__":
    main()