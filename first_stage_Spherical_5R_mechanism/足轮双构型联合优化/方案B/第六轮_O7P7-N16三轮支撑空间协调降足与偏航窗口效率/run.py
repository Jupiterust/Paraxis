"""Approved A package. Dispatch only when the same-point gate has a unique choice."""
from tangent import *
from margins import *

def table(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(field for row in rows for field in row)))
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v,ensure_ascii=False,default=encode) if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in row.items()})

def main():
    sys.stdout.reconfigure(encoding='utf8')
    r,book,plan,q,x,k,ref,ap=load_inputs()
    point=start(q,k,ref)
    p,force=fixed_wrenches(r,q)
    old=old_series(r,point,k,q,x,plan)
    M,P,linear,cs,J=quick(point,k,q,plan)
    phys,rows,G,scales=geometry(point,k,q)
    rec=recovery(G,scales,M,rows,phys,point,q,k)
    intervals,tight=direction_intervals(point,k,q,plan)
    nm=[n16_map(r,ap,point,q,k,j) for j in (0,1)]
    n33=next(z for z in ap['appendix'] if int(z['id'])==33)
    foot=r.j(n33['path'],'全部足底材料顶点，不含切槽空区')
    windows=window_rows(point,k,q,ref,phys,rows,nm,cs,intervals)
    measures=[]
    gate={}
    resolution=dict(full_sole_drop_mm=.00005,D_mm=.0001,mB_mm=.00005,mL_mm=.00005)
    mat=[]
    input_bounds=np.array([2,2,.010,.002,.002,.050])
    for name,u in cs.items():
        z=intervals[name]
        v,d=explicit(point,k,q,u)
        vals=linear@u
        same=mx(J@u-a([1.,(linear@cs['原路线延续'])[1],0.]))
        if name!='原路线延续':
            assert same<1e-10
        for j,side in enumerate('LR'):
            poly=next(a for a in foot['features'] if a['properties'].get('profile')=='HPT_slot32' and a['properties']['physical_leg']==side)
            local=a(poly['geometry']['coordinates'][0][:-1])*.001
            # Foot angular velocity is pure yaw and all materials, lower/upper,
            # have identical vertical velocity, independent of z thickness.
            xaxis=yaw(point[3][j])
            aug=local@np.array([xaxis,np.cross(UP,xaxis)])
            wpts=np.c_[aug[:,:2],np.full(len(aug),poly['properties']['z_contact_mm']*.001)]+point[2][j]['E']
            materialv=[d[j]['E']+np.cross(v[16+3*j]*UP,Q-point[2][j]['E']) for Q in wpts]
            assert mx(a(materialv)[:,2]-d[j]['E'][2])<1e-15
            mat.append(dict(direction=name,side=side,body_reference_point_rate_mm=a(d[j]['E'])*1000,
              points_lower_world_m=wpts,points_lower_rate_mm=a(materialv)*1000,
              vertical_rates_bounds_mm=[w*1000 for w in z['feet_rate_bounds_m'][j][2]],
              all_lower_upper_and_reference_same=True,unique_minimum=False))
        given=[w for w in windows if w['direction']==name and w['category']=='内部']
        missing=[w['row'] for w in given if not w['margin_lower']>0]
        usable=sorted([w for w in given if w['quarter_limit_mm'] is not None],key=lambda w:w['quarter_limit_mm'])
        shortlist=usable[:2]
        H=float(np.nextafter(min(.5,*[x['quarter_limit_mm'] for x in shortlist]),0.))
        predicted=[H*q0[0] for q0 in z['metrics_bounds'][:4]]
        roll_cost=max(abs(x) for x in z['log_rate_bounds_deg'][0])
        roll_lower=0. if z['log_rate_bounds_deg'][0][0]<=0<=z['log_rate_bounds_deg'][0][1] else min(abs(x) for x in z['log_rate_bounds_deg'][0])
        spans_z=z['input_bounds']
        within=all(max(abs(x0),abs(x1))<=bound for (x0,x1),bound in zip(spans_z,input_bounds))
        eligible= not missing and within and min(x0[0] for x0 in z['metrics_bounds'][:4])>0 and z['delta_kappa'][0]>0 and H>0 and min(predicted)>max(resolution.values())
        assert mx(G@v)<1e-11
        gate[name]=dict(qualifies=eligible,scale_mm=H,scale_is_only_A_bound=True,control=shortlist,
              step_hard_cap_controls=H==np.nextafter(.5,0.),
              margins_below_or_missing=missing,nominal_first_order_lower_mm=predicted,resolution_mm=resolution,
              input_bounds_pass=within,max_positive_roll_consumption_deg_per_mm=[roll_lower,roll_cost],
              same_a_b_and_division_by_original_linear_system=(name!='原路线延续'),linear_equation_residual=same)
        measures.append(dict(direction=name,p=u[0],z=u[1],beta=u[2],omX=u[3],omY=u[4],omZ=u[5],
              a=vals[0],rho=vals[1],rB=vals[2],rL=vals[3],kappa=vals[4],
              delta_kappa=linear[4]@cs['原路线延续']-vals[4],
              log_rate_deg=np.rad2deg(jlog(point[-1])@u[3:]),H_mm=H,pass_=eligible,
              metrics_intervals=z['metrics_bounds'],input_intervals=z['input_bounds'],
              delta_kappa_interval=z['delta_kappa'],rB_minus_baseline=z['rB_minus_baseline'],
              rL_minus_baseline=z['rL_minus_baseline']))
    A,B='升降偏航协调','横滚协同'
    loss={
      'kappa_升降减横滚': [intervals[A]['metrics_bounds'][4][0]-intervals[B]['metrics_bounds'][4][1],
                            intervals[A]['metrics_bounds'][4][1]-intervals[B]['metrics_bounds'][4][0]],
      'rB_升降减横滚': [intervals[A]['metrics_bounds'][2][0]-intervals[B]['metrics_bounds'][2][1],
                         intervals[A]['metrics_bounds'][2][1]-intervals[B]['metrics_bounds'][2][0]],
      'rL_升降减横滚': [intervals[A]['metrics_bounds'][3][0]-intervals[B]['metrics_bounds'][3][1],
                         intervals[A]['metrics_bounds'][3][1]-intervals[B]['metrics_bounds'][3][0]],
      'Roll最大正消耗_横滚减升降': [gate[B]['max_positive_roll_consumption_deg_per_mm'][0]-gate[A]['max_positive_roll_consumption_deg_per_mm'][1],
                                     gate[B]['max_positive_roll_consumption_deg_per_mm'][1]-gate[A]['max_positive_roll_consumption_deg_per_mm'][0]]}
    assert min(v[0] for v in loss.values())>0.
    assert gate[A]['qualifies'] and gate[B]['qualifies'],gate
    # Neither branch dominates. The common configuration stays at Q1;
    # H is only used to compare constraints and is never used as a target.
    out('A_Q1同点核验.json',dict(root_key=q['key'],s=plan['s'],contact=q['only_mode'],contacts=p,
       q1_body=q['body'],C1_fixed_ref=q['body_world_ref_m'],body_log_deg=np.rad2deg(point[-1]),
       endpoint_source_intervals=q['root_bounds'],heading_rad=point[3],
       axle=[w['axis'] for w in q['end_wheels']],phases=q['nominal_phases'],
       old_leg_root_key=q['old_leg_root_key'],current_points=point[2],q1_model_angles=dict(legs=q['upper_motor_deg'],theta=q['theta_deg'],
       ankle=q['local_ankle_deg'],N16=q['N16_angle_deg']),old_derivative=old,
       static_same_point=force,physical_rows=rows,rank=rec,closed_form_basis=M,primary_metrics_coefficient=linear,
       case_values=measures,cases_physical_24={name:explicit(point,k,q,u)[0] for name,u in cs.items()},
       determinant_sensitivity=tight,case_bounds=intervals,foot_material=mat))
    table('A_方向比较.csv',measures)
    table('A_逐窗四分之一触界.csv',windows)
    out('A_目标选择与停点.json',dict(selected=None,physical_target=None,status='未裁决指标取舍，A包停',
        Q1_unchanged=True,results=gate,directional_comparisons=loss,B='未执行',C='未执行',D='未执行'))
    out('执行与终检.json',dict(task_SHA256=SHA,used=dict(A=0,B=0,C=0,D=0),prior=book['cumulative'],
        cumulative=book['cumulative'],physical_targets=[],calls=[],strict_interval_boxes=0,finite_difference_probes=0,open_packs=['A'],
        certificates_intact=1,promotions=0,source_files=r.finish()))
    (OUT/'求解调用.jsonl').touch()
    out('物理目标账.json',dict(source_key=q['key'],new_targets=[],attempts=0,book='A 只作同点解析，B/C/D 未执行'))
    print('gate',[(n,x['scale_mm'],x['qualifies'],[(v['row'],v['quarter_limit_mm']) for v in x['control']]) for n,x in gate.items()])
    print('compare',loss,'files',len(r.data),'scaled residual',rec['residual_scaled'],'rank 17 s',rec['scaled_singular_values'][16])

if __name__=='__main__':
    main()

