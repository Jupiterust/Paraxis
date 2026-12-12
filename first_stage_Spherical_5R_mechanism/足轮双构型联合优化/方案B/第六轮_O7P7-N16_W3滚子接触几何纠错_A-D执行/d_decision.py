from meter import *
import numpy as np
from mpmath import iv
from wrench import transfer
from w3_matrix import mx,lift
iv.dps=45
def i(x):return iv.mpf(x)
def up(v):return np.nextafter(float(v.b),np.inf)
def lo(v):return np.nextafter(float(v.a),-np.inf)
def pair(v):return [lo(v),up(v)]
a=np.asarray
r=read(O/'A_授权及冻结源原件.json')['index']
g=read(O/'A_接触关口.json');d=read(O/'A_同帧源数据.json')
def rd(k):
 p=Path(r[k]['path']); assert digest(p)==r[k]['sha256'];return read(p)
def dump(k,x):write(k,json.loads(json.dumps(x,default=lambda x:x.tolist())))
sha=digest(O/'D1_几何与传递独核.json')
def bounds(old):
    # Scalar outward propagation on already archived intervals, not an
    # interval pose-box evaluation or an additional optimization.
    b=list(map(i,d['B11']['thresholds'][-1]['affine_components']))
    logK=list(map(i,old['metric_coeff_enclosure']['k']))
    logRoll=list(map(i,old['metric_coeff_enclosure']['roll']))
    rb=d['mechanics']['root_bounds'][1];p=d['mechanics']['body']
    err=d['mechanics']['proof']['position_input_guard_m']
    d0=[i(rb['O'][k])-i(p[j])+i([-err,err]) for k,j in enumerate([0,1,5])]
    m=(i(rb['C'][2])-i(rb['O'][2]))/(i(rb['C'][0])-i(rb['O'][0]))
    # Right C stationary -> length OC derivative zero -> vRx + m*vRz=0.
    # Solve that equality for v_body_z. Insert in archived rho affine form.
    # v_body_z = -vx/m - wx*d_y + wy*(d_x-d_z/m)+wz*d_y/m.
    cv=-b[4]/m;cx=b[1]-b[4]*d0[1];cy=b[2]+b[4]*(d0[0]-d0[2]/m);cz=b[3]+b[4]*d0[1]/m
    assert lo(cv)>0 and lo(cz)>0
    # |world wx| bounded from original log roll under old world wy,wz box.
    wy=i([-.002,.002]);wz_all=i([-.05,.05]);w_roll=i([-.01,.01])
    wx=(w_roll-logRoll[4]*wy-logRoll[5]*wz_all)/logRoll[3]
    # Body X recovery >= 0.60 sets vx <= -0.0006 m/mm.
    rest=b[0]+cv*i(-.0006)+cx*wx+cy*wy+b[5]*i([-2.,2.])
    rho=i(2.7166487106598143)
    wz_lower=(rho-i(up(rest)))/cz
    assert lo(wz_lower)>0
    kz=logK[3]*wx+logK[4]*wy+logK[5]*i([lo(wz_lower),.05])
    return dict(O_right_arm_m=list(map(pair,d0)),slope_C_R=pair(m),
         rho_affine_coefficients=dict(vx=pair(cv),wx=pair(cx),wy=pair(cy),wz=pair(cz)),
         roll_world_x_rate_rad_per_mm=pair(wx),rho_without_world_wz_upper=up(rest),
         world_wz_lower_rad_per_mm=lo(wz_lower),kappa_conservative_lower_deg_per_mm=lo(kz),
         prerequisites='W3右CPE静止；原B11外包、相同六观察、14端口与单位降足；原坐标传递保护；不依赖C3最优性。')
with op('explicit','D2',sha):
    z=read(O/'D1_独立矩阵.json');K=a(z['K']);x=read(O/'D-LP3_结果.json')
    c=read(O/'C3_结果.json');old=rd('A_Q1速度和三域.json');w0=rd('D_尺度阈值与W0共同域有据对照.json')
    assert x['raw']['success'] and c['raw']['success']
    ps=[]
    for name in ('DS','IPM'):
        f=transfer(g,d['archive']['checks']['Q1_K012_'+name],True)
        p=read(O/('B3_原向量与纠正后端点力.json' if name=='DS' else 'B4_原向量与纠正后端点力.json'))
        delta=mx(f['new_ground_on_roller_world_N']-a(p['new_ground_on_roller_world_N']))
        assert delta<1e-10
        ps.append(dict(backend=name,max_force_N=delta,max_moment_Nm=max(map(mx,f['move_delta_moment_Nm'].values())),
           ankle_torque_diff_Nm=mx(f['axes12_Nm']-a(p['axes12_Nm'])),passive_residual_Nm=mx(f['passive_residual_Nm'])))
    # All null coordinates are bounded by command/observed magnitude with
    # the smallest singular value; translate dual stationarity residual.
    P=np.vstack((z['U'],z['H'],a(z['obs'])/100))
    Pcap=np.r_[[.05]*14,np.array([2,2,.01,.002,.002,.05])/100]
    with op('decomposition','D2',sha):
        sig=np.linalg.svd(P@K,compute_uv=False)
    min_sigma=float(sig[-1])*(1.-1e-10)
    assert min_sigma>0
    ycap=float(np.linalg.norm(Pcap))/min_sigma
    epsilon=1e-10+np.sqrt(K.shape[1])*x['stat_error']*ycap
    assert x['dual_sign_error']<=0
    normalized=[]
    for rr in (c,x):
        v=a(rr['v']);obs=a(z['obs'])@v;turn=a(z['task'])@v;vel=a(z['end'])@v
        assert abs(turn[0]-1)<1e-10 and abs(turn[1]-2.7166487106598143)<1e-10
        assert mx(vel)<1e-12 and mx(a(z['E'])@v)<1e-12
        normalized.append(dict(port14_rad_per_mm=(np.vstack((z['U'],z['H']))@v),obs=obs,task=turn,
           both_contact_vel_m_per_mm=vel,world_yaw_rad_per_mm=v[5],world_yaw_deg_per_mm=np.rad2deg(v[5]),
           WA_R_hub_and_roller=v[23:],active=['机身X恢复0.60','机身对数Roll −0.010','世界Pitch率−0.002'],
           command_conversion='以左足实际降足速率 mm/s 乘本表 rad/mm 得 rad/s；再乘60/(2pi)得 rpm。'))
    proof=bounds(old)
    assert 1.4151292285649564 < proof['kappa_conservative_lower_deg_per_mm'] <= x['raw']['objective']
    nominal=x['raw']['objective'];upper=w0['w0_new_C4_certified_interval'][1]
    art=dict(both=normalized,raw_objective_abs_diff=abs(nominal-c['raw']['objective']),
      transferred_wrench_checks=ps,nominal_equality_gap=mx(a(z['E'])@a(c['v'])),
      nominal_lower_dual= x['dual_value']-epsilon,nominal_upper_observed=nominal,
      nominal_dual_stationarity_guard=epsilon,null_reduced_resource_min_sig=min_sigma,
      W3_provenance_lower=proof,W0_upper_conditional=upper,
      conditional_cost_gap_at_least_deg_per_mm=proof['kappa_conservative_lower_deg_per_mm']-upper,
      nominal_objective_difference_deg_per_mm=nominal-1.415128483,
      grade='W3切向名义解；可信输入误差内有代数下界。W0上界按上轮三方裁定为条件性；严格跨车型定量排序保留该条件。')
    dump('D2_独立见证与有据下界.json',art)
    print('W3 robust lower',proof['kappa_conservative_lower_deg_per_mm'],'nominal',nominal)
