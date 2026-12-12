"""A-card signed roll obstruction, with all possible matching inputs bounded."""
from gradient import *
import csv, sys, itertools, math
from inputs import *

def array(a):return list(map(bounds,a))
def mv(a):return list(map(mid,a))
def csvout(path,data):
    with path.open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for w in data for k in w)))
        writer.writeheader()
        for z in data:
            writer.writerow({k:json.dumps(w,ensure_ascii=False) if isinstance(w,(tuple,list,dict)) else w for k,w in z.items()})

def normalized_intervals(s,g,name):
    if name=='a':return [iv.mpf(vv) for vv in s['q']['metric_coeff_enclosure']['a']]
    return [iv.mpf(vv) for vv in s['q']['metric_coeff_enclosure'][name]]

def replay(s,g):
    q,w,j=s['q'],s['w'],s['j']
    assert w['domain']=='D2' and w['case']['fixed'] and w['case']['roll']==.01 and w['case']['tB']==w['case']['tL']==.6
    assert w['range']==[1.4151277373064977,1.4151292285649564]
    U=w['nominal_witness_u'];meta=w['metrics_enclosure'];col=q['input_caps']
    assert col==CAP
    x=g['u']
    task={}
    for name,row in q['metric_coeff_enclosure'].items():
        t=dot([iv.mpf(vv) for vv in row],x)
        task[name]=bounds(t)
    assert task['a'][0]<1<task['a'][1] and task['a'][0]>.9999
    assert max(q['b_fixed'][0],task['b'][0])<=min(q['b_fixed'][1],task['b'][1])
    assert meta['rB'][0]>=.60 and meta['rL'][0]>=.60 and max(-meta['roll'][0],meta['roll'][1])<=.010+1e-12
    assert all(abs(u)<=c for u,c in zip(U,col)) and U[4]==-.002
    assert q['rank']['point_geometry_rank']==17 and q['rank']['nullity_with_air_free_rotor']==7
    D=q['closed_basis']
    exact=[dot(vv,U) for vv in D]
    err={}
    for label in ('等式','活动单边'):
        err[label]=max(abs(dot(rr['row'],exact)) for rr in q['row_keys'] if rr['kind']==label)
        assert err[label]<1e-12
    assert all(p['min_max_reference_vertical_rate_same'] for p in q['material'])
    assert s['b11']['yaw_nonpositive_implies_collective_b_upper'] < -1.318725
    wheel={x['wheel']:dict(axis=x['axis'],height_gap_m=x['contact_gap_m'],contact_count=len(x['contact_xyz_m'])) for x in j['end_wheels']}
    return dict(nominal=U,same_source_exact_form=w['exact_input_affine_intervals'],archived_inequality_certificate=meta,
        independent_coefficient_propagation=task,equality_residual=err,reference=s['ref']['Q_pose_reference'],rank=17,
        signed_arm='left axle from nonzero heading and K012',wheels=wheel,phase=q['phases'],
        left_drop_horizontal='主轮固定高度及左足水平给出 z(E)=R+(1-w)CE_z。全部实体轮廓点与E竖向同速。',
        branch=q['branches'],certified_kappa=w['range'],active_caps={'omega_y':U[4]},angle_margins=j['window'])

def select(s,m,src):
    coeff=s['q']['metric_coeff_enclosure']
    nn=s['q']['metric_coeff']
    pairs=[]
    for i,k in itertools.combinations(range(6),2):
        with m.op('minor',f'{i}/{k}',cap=15,emit_count=1,source=src):
            aa,bb=[iv.mpf(coeff['a'][l])*CAP[l] for l in (i,k)]
            dd,ee=[iv.mpf(coeff['b'][l])*CAP[l] for l in (i,k)]
            de=aa*ee-bb*dd
            nominal=(nn['a'][i]*nn['b'][k]-nn['a'][k]*nn['b'][i])*CAP[i]*CAP[k]
            pairs.append(dict(columns=[i,k],nominal=nominal,signed=bounds(de),absolute=bounds(abs(de))))
    choice=max(pairs,key=lambda x:abs(x['nominal']))
    assert choice['columns']==[2,5] and choice['absolute'][0]>max(a['absolute'][1] for a in pairs if a is not choice)
    return choice,pairs

def windows(s,g):
    name=['p','z','gamma_prime','omega_X','omega_Y','omega_Z']
    raw=g['v']
    q=g['state'];fr=g['prefix']
    # Enforce a=0 as an analytic identity, reducing the interval cancellation
    # for gamma. a=0 iff tan(gamma)*cos(chi) is constant.
    tc=iv.sin(q['gamma'])/iv.cos(q['gamma'])
    proper=tc*iv.sin(q['chi'])*fr['chi_d']/((1+tc*tc)*iv.cos(q['chi']))
    assert raw[2].a<=proper.a and raw[2].b>=proper.b
    raw=raw.copy();raw[2]=proper
    rows=[]
    guards={}
    scales=[]
    for r in s['rows']:
        cat=r['category']
        if cat!='内部':
            rows.append(dict(key=r['key'],category=cat,type=r['type'],scope='原齐次活动行恒等' if cat=='活动' else '工程待证，沿用原证据'))
            continue
        row=json.loads(r['coeff'])
        m=float(r['margin'])
        assert m>0
        # The original common and Weyl rate models are sublinear; a
        # direction bound by the coordinate envelopes is a valid (looser)
        # original bound without importing previous reduced-family rates.
        # For an affine row, the native archived error is inflated by
        # coordinate 1-norm plus 1 to retain the full old guard.
        if r['type']=='affine':
            d=dot([v(x) for x in row],raw)
        else:
            assert r['type'] in ('common','norm')
            # Coordinate± bounds share the same positive homogeneous
            # common/norm contribution. Round coefficient magnitudes out.
            d=sum(v(abs(x)+1e-12)*abs(y) for x,y in zip(row,raw))
        er=float(r['rate_guard'])*(1+sum(ab(x) for x in raw))
        d=d+v(0,er) if r['type']=='affine' else d+v(er)
        up=float(d.b)
        ratio=m/(4*up) if up>1e-50 else None
        if ratio is not None:
            scales.append((ratio,r['key']))
        rows.append(dict(key=r['key'],category=cat,type=r['type'],unit=r['unit'],
                         old_margin_lower=m,conservative_consume=bounds(d),quarter_ratio=ratio,
                         note='同点原生产守界。A卡未产生任何端点或中途姿态。'))
    scales.sort()
    cut=min(.10*.1,scales[0][0])
    assert scales[0][0]>.01 and math.isclose(cut,.01,rel_tol=1e-14)
    delta=.5*cut
    bef=[x*delta for x in raw]
    # Three whole-body rotation input rates are dictated by the
    # proposal. The gamma component is only an initial rate, not
    # an upper bound on P0 total compensator input.
    return dict(v=raw,delta=delta,ranked=scales,rows=rows,before=bef)

def interval_roll(s,g,front,choice):
    assert 3 not in choice['columns'] and 4 not in choice['columns']
    h=v(.1)
    uy=g['u']
    # Prefix world omega_X is constant and saturates the normalized
    # infinity norm by positive dominance of projected g_X.
    assert bounds(front['v'][3])[0]<-.002<bounds(front['v'][3])[1]
    wx0=-v(CAP[3])*v(front['delta'])
    front_Tx=v(CAP[3])*v(front['delta'])
    # If the prefix meets its signed 10% resource budget, any permitted
    # certified prefix upper bound is at most the 10% threshold. Thus
    # the fixed nonmatching roll command cannot hit the generation clip.
    spare=v(.90)*v(CAP[3])*h
    wx1=uy[3]*h
    assert float(spare.a)>float(abs(wx1).b)
    wx=wx0+wx1
    # Use the most generous actual drop still allowed by the signed task
    # tolerance. All successful paths must obey axiswise total L1 budgets.
    bndA=.100010
    budget=[v(x)*v(bndA) for x in CAP[3:]]
    # Geodesic triangle in SO(3), pinning the branch |r|<pi over a putative
    # valid whole path. Use rotation L1 movement as an upper bound on
    # geodesic length. J_l^-1 = I - [r]/2 + c[r]^2, c<=.084 for |r|<.007.
    R=length(g['state']['log'])+sum(budget)
    assert float(R.b)<.007
    J2=v(.084)*R*R
    Y=abs(g['state']['log'][1])+budget[1]+(R/2+J2)*sum(budget)
    err=R*budget[1]/2+Y*budget[2]/2+J2*sum(budget)
    dr=wx+v([-float(err.b),float(err.b)])
    deg=dr*(180/iv.pi)
    thr=v(.010)*h
    excess=-deg-thr
    assert float(excess.a)>0
    midrev=wx-uy[3]*h
    return dict(task_h_mm=.1,actual_A_allowed_upper_mm=bndA,assumption='若P两段符合签批N/T资源与原支并完成共同任务，以下范围必须成立；无放宽资源。',
        _front_nominal_Roll_increment_rad=bounds(wx0),
        front_accumulated_Roll_rad=bounds(front_Tx),
        certified_future_roll_input_available_at_least_rad=bounds(spare),
        required_second_fixed_roll_rad=bounds(wx1),net_fixed_world_roll_rad=bounds(wx),
        frame='旋转以世界轴左乘。旋转向量r=Log(R Rref^T)按已归档原参考及连续主值支。',
        max_rotation_log_norm_rad=float(R.b),maximum_accumulated_axis_rotation_rad=[float(x.b) for x in budget],
        max_log_Y_rad=float(Y.b),maximum_nonlinear_roll_correction_rad=float(err.b),
        final_signed_log_Roll_change_deg=bounds(deg),maximum_signed_allowed_roll_deg=float(thr.b),
        roll_consumption_excess_lower_deg=float(excess.a),pure_added_prefix_world_roll_rad=bounds(midrev),
        conclusion='固定的非匹配Roll指令与签批净Roll窗口冲突。即便给其余匹配变量完整许可资源，也无法抵消这段违反。')

def main():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter()
    with m.pack('A','A卡唯一配对放行与独立同点取证'):
        f=OUT/'A_同源映射快照.json'
        raw=f.read_bytes()
        m.cache(f.name,digest(raw));s=json.loads(raw)
        with m.op('independent','A01独立算术回读',cap=1,emit_count=1,source=digest(raw)):
            g=derive(s)
            baseline=replay(s,g)
            choice,pairs=select(s,m,digest(raw))
            front=windows(s,g)
        with m.op('release','A02唯一配对放行',cap=1,emit_count=1,source=digest(raw)):
            result=interval_roll(s,g,front,choice)
            # Leading sizing estimates are explicitly separate from the
            # exact guarded threshold exclusion. First-order adjustment to
            # the yaw free variable accounts for the front's net task and
            # any clipping of the nonmatching y-axis instruction.
            qi=s['q']['metric_coeff_enclosure']
            pre=front['before']; U=g['u']; h=v(.1)
            planned=pre.copy()
            for i in (0,1,3,4):
                rem=h*CAP[i]-abs(pre[i])
                add=min(ab(h*U[i]),mid(rem))
                planned[i]=pre[i]+v((-1 if mid(U[i])<0 else 1)*add,1e-12)
            am,bm=([iv.mpf(x) for x in qi[key]] for key in ('a','b'))
            stay=[0,1,3,4]
            ba=h-sum(am[i]*planned[i] for i in stay)
            bb=h*iv.mpf(s['q']['b_fixed'])-sum(bm[i]*planned[i] for i in stay)
            dd=am[2]*bm[5]-am[5]*bm[2]
            planned[2]=(ba*bm[5]-am[5]*bb)/dd
            planned[5]=(am[2]*bb-bm[2]*ba)/dd
            k=[iv.mpf(x) for x in qi['k']]
            leading=dict(
                prefix_linear_yaw_deg=bounds(dot(k,pre)),
                post_fixed_input_local_cost_shift_estimate_deg_per_mm=bounds(g['cost_delta']*front['delta']),
                net_same_point_task_match_inputs=array(planned),
                same_point_match_net_cost_difference_P_minus_D_deg=bounds(dot(k,[p-h*u for p,u in zip(planned,U)])),
                scope='仅名义同点预判，配对恢复匹配已用两个固定变量；判断以跨全段资源下的净Roll排除为准。未给出K_D、K_P或G的可实现区间。')
            decision=dict(status='A包不放行',physical_calls=0,new_poses=0,finite_target_created=0,
                D1='未开放',P0='未开放',P1='未开放',original_certificate=1,promotions=0,cumulative=12377,
                h=.1,descent_tolerance=1e-5,convergence_tolerance=3e-5,rho_fixed=s['q']['b_fixed'],input_units=['mm','mm','rad','rad','rad','rad'],
                signed_original_nominal_caps=CAP,baseline=baseline,
                gradient=dict(f_at_Q1=bounds(g['base']['k']/g['base']['a']),denominator=bounds(g['base']['a']),
                  left_steer_arm_m=bounds(g['base']['arm']),columns=g['cols'],world_normalized_equal_height_covector=array(g['l']),
                  projection_denominator=bounds(g['n']),projected_gradient=array(g['proj']),normalization_index=g['pivot_index'],
                  w=array(g['w']),physical_equal_height_direction=array(front['v']),grad_dot_direction=bounds(g['cost_delta']),
                  tangent_identity='w由Π投影，a Cw=0；以tan(γ)cos(χ)恒定的K012等高微分交叉核γ′。右侧主辅轮锁定右支，双轮缘相容。'),
                prefix_scale_mm=front['delta'],tight_rows=front['ranked'][:8],prefix_input_first_order=array(front['before']),
                P0_algebra='等高使T=tanγ cosχ固定。主轮中心高度固定、C_x负根、χ滚动ODE悬臂非零处可消去γ。只完成同点固定支检查。未生成新姿态或提供滚动及载荷证书。',
                matching_pair=choice,all_minors=pairs,first_order_prediction=leading,rolling_exclusion=result,
                stop_reason='P的净横滚必须小于签批允许值。按唯一生成规则，等高与下段世界横滚的累计值被固定，而从世界角运动到原相对旋转对数的全部可允许非线性修正仍不足以恢复可行。签批A关不开放D1。',
                unchanged_evidence='前缀、连续承载、横桥/CPE分离、实体避让、装拆和足底接载没有本轮新证明。')
            csvout(OUT/'A_逐窗与首次尺度.csv',front['rows'])
            csvout(OUT/'A_15项匹配子式.csv',pairs)
            pjson(OUT/'A_配对放行卡与停点.json',decision)
            print(json.dumps(dict(delta=front['delta'],tight=front['ranked'][:3],match=choice,roll=result,
                 prefix_and_match=leading),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
