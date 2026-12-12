import numpy as np
from w3_matrix import mx
def transfer(g,y,order=False):
    # Forces act from ground on the indexed physical roller, in world.
    # Archive rows explicitly anchor the registered zero-shear, no-couple model.
    a=np.asarray;Z=a([0.,0.,1.]);e=a(g['e']);C=a(g['mid_mm'])/1000
    H=a(g['S_mm'])/1000;O=a(g['C_mm'])/1000
    E=a(g['ends_mm'])/1000
    A=y['full_matrices'];p=y['slotted_forces'];x=a(y['x'])
    ind=[i for i,j in enumerate(p) if j['wheel']=='WA-R'];assert len(ind)==2 and A['mu']==0
    vals=a([j['world_N'] for j in p]);points=a([j['point_m'] for j in p])
    assert mx(vals-x[:-1].reshape(-1,3))<1e-12
    force=vals[ind];P=points[ind];N=force[:,2];q=(P-C)@e
    assert mx(P-(C+q[:,None]*e))<1e-13
    assert np.all(N>=0) and mx(force[:,:2])<1e-13
    zero=int(np.argmin(N));live=1-zero
    assert N[zero]==0 and N[live]>45.9 and abs(q[live])<1e-12
    sz=(E-C)@e
    w=(sz[1]-q[live])/(sz[1]-sz[0]);weights=a([w,1-w])
    F=weights[:,None]*force[live]
    if order:
        # Centered line couple formula independently from normal equilibrium.
        lead=(N[live]*q[live])/(sz[1]-sz[0])
        F=a([N[live]/2-lead,N[live]/2+lead])[:,None]*Z
    dF=F.sum(0)-force.sum(0)
    dM={lab:np.cross(E-r,F).sum(0)-np.cross(P-r,force).sum(0)
       for lab,r in [('world datum',a([0,0,0.])),('W3 hub H',H),('roller C',O),('line midpoint',C)]}
    passive_delta=a([a(g['a_h'])@dM['W3 hub H'],a(g['a_r'])@dM['roller C']])
    aa=a(A['A']);bb=a(A['b']);oldEq=aa@x-bb
    arc=a(A['motor']);loads_in=x.copy();loads_in[-1]=0
    unchanged=arc@loads_in+a(A['gravity'])
    arc0,arc1=[arc[:,3*i:3*i+3] for i in ind]
    cc=(sz-q[0])/(q[1]-q[0])
    newmotor=sum(((1-t)*arc0+t*arc1)@f for t,f in zip(cc,F))
    oldmotor=sum(arc[:,3*i:3*i+3]@vals[i] for i in ind)
    newtor=-unchanged-(newmotor-oldmotor)
    cap=a(A['cap']);marg=cap-abs(newtor)
    float_rest=oldEq[:6]+np.r_[dF,dM['world datum']] # dF=0, so same moment about archived CG
    pass_rest=oldEq[6:]+passive_delta
    assert max(mx(dF),mx(float_rest),mx(pass_rest),mx(a(y['axes12_Nm'])-newtor))<1e-10
    assert min(marg)>0 and np.all(F[:,2]>0)
    assert mx(F[:,:2])==0 and mx(E[:,2])<1e-11
    return dict(backend=y['backend'],original_x=x,original_slotted_forces=p,original_load=y['loads'],
       original_matrices=A,physical_old_w3_indices=ind,old_s_m=q,original_loaded_input_array_index=ind[live],
       original_loaded_slot=p[ind[live]]['slot'],historical_zero_outside_slot=p[ind[zero]]['slot'],
       old_force_world_N=force,weights=weights,new_points_world_m=E,references_world_m=dict(hub=H,roller=O,mid=C),
       new_ground_on_roller_world_N=F,hub_action_at_H_world_N_Nm=np.r_[F.sum(0),np.cross(E-H,F).sum(0)],
       equal_opposite_CPE_on_aux_contact_increment_world_N_Nm=-np.r_[F.sum(0),np.cross(E-H,F).sum(0)],
       move_delta_F_N=dF,move_delta_moment_Nm=dM,passive_gravity_Nm=y['passive_gravity_Nm'],
       passive_residual_Nm=pass_rest,new_floating_residual_N_Nm=float_rest,axes12_Nm=newtor,
       axes12_cap_Nm=cap,axes12_margins_Nm=marg,old_ankle_wrench_archive=y['ankle_wrench_raw'],
       same_CPE_contact_force_couple=True,source_original_eq=oldEq,
       friction_mu=0,friction_tangent_N=F[:,:2],
       meaning='这里只传递等效地面载荷增量。原轮组件冻结重力与质心照旧，完整安装反力需叠加原组件重力。')
