"""Scalar same-point source error certificates for local rod/CPE rates."""
from c_proxy import *

def pitch_interval(env,coeff):
    """Coefficient of physical CPE Pitch, using original steering constraint."""
    e=env
    mg=e['mg']
    q=e['q']
    b,R,P,h,_=e['point']
    I=mg.I
    w=coeff[3:]
    O=[mg.cross(w,[mg.qi(q,i,'O',j)-I(b[j],4e-9) for j in range(3)]) for i in (0,1)]
    vo=[coeff[0]*I(.001)+O[0][0],O[0][1]-O[1][1],coeff[1]*I(.001)+O[0][2]]
    a=I(h[0],q['proof']['endpoint_chi_source_error_bound']+q['proof']['chi_Taylor_tail_rad']+2e-12)
    c,s=iv.cos(a),iv.sin(a)
    arm=mg.dot([mg.qi(q,0,'W',j)-mg.qi(q,0,'O',j) for j in range(3)],[c,s,I(0)])
    hp=(s*vo[0]-c*vo[1])/arm
    pp=[mg.qi(q,0,'E',j)-mg.qi(q,0,'C',j) for j in range(3)]
    tan=-pp[2]/pp[0]
    t=tan*c
    tprime=(1+tan*tan)*c*coeff[2]-tan*s*hp
    return tprime/(1+t*t)

def check_error(env,items):
    mg=env['mg']
    c=env['fit']['physical_24_coeff']
    gamma=[pitch_interval(env,col) for col in zip(*env['ci'])]
    g=[mg.span(t) for t in gamma]
    fixed_phi_guards=[]
    for i,p in enumerate(env['point'][2]):
        # 1 nm lengths, original Q1 point-coordinate bounds. Error in
        # normalized CE projected onto the sagittal plane is governed by
        # CE_x,z; convert chord error into an angle error.
        bounds=env['q']['root_bounds'][i]
        ec=[]
        for key in ('C','E'):
            err=max(abs(v-p[key][j]) for j,br in enumerate(bounds[key]) for v in br)
            ec.append(err)
        d=2*(sum(ec)+1e-9)/env['k']['CE']
        n=env['nmap'][i]
        u0=.05
        a0=max(abs(n['G'][:,0]))
        bs=min(abs(n['B']))
        L=min(n['L'])
        # |eye'| ≤ .05, root implicit speed bound guarded away from B=0.
        gain=(a0+1e-6)/(bs-1e-6)
        endpoint_guard=max(u0,.024*gain)*d+3e-9
        assert endpoint_guard<PAD_M
        # Differentiate the analytic crank gain and projection w.r.t the
        # inherited pitch uncertainty. Norms below are deliberately loose.
        dir_rate=(u0+.024*gain)/L
        dB=.024*dir_rate+.024*gain
        dA=u0*dir_rate+u0
        dg=(dA+gain*dB)/(bs-1e-6)
        dv=max(u0,.024*(dg+gain*gain))*d+3e-9
        assert dv<3e-6
        fixed_phi_guards.append(dict(side='LR'[i],archived_CE_endpoint_coord_deviation_max_m=ec,
            pitch_value_guard_rad=d,N16_implicit_gain_upper=gain,eye_or_crank_position_error_m=endpoint_guard,
            rod_endpoint_velocity_error_m_per_pitch_rad=dv))
    assert all(lo>=x-1e-7 and hi<=x+1e-7 for x,(lo,hi) in zip(c[15],g))
    for item in items:
        if item['exact_zero']:
            continue
        derivative=iv.mpf([min(x[0] for x in item['source']['derivative_per_pitch_rad_m']),
                           max(x[1] for x in item['source']['derivative_per_pitch_rad_m'])])
        item['approach_affine_coeff_bounds']=[mg.span(-1000*derivative*t) for t in gamma]
    return dict(left_relative_pitch_rate_iv=g,per_side=fixed_phi_guards,
        source_mapping_guard_m=PAD_M,pad_in_half_samples_mm=PAD_M*1000,
        meaning='固定位姿的上游标量误差经CE方向、隐式曲柄传动、眼心与圆柱最近投影传播；调用严格区间盒0次。右CPE相对于水平板的俯仰锁定来自K012等式。')
