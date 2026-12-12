from meter import *
import numpy as np
from math import sqrt,sin,cos,atan2,pi,asin
from scipy.spatial.transform import Rotation
ar=np.asarray
gfile=BASE/'A_两路线起点与锁定节点.json'
a=read(gfile);R=a['R']
assert a['pass_R']
parentsha=digest(gfile)
with reserve('explicit','R1',parentsha,'K012/R1 same signed target',parent='A/R0'):
    # One analytic evaluation of the original signed chart: split the
    # scalar domain without generating sub-poses or solving its IVP.
    G=R['g0_mm'];tid=R['targets_mm'][0];seed=G/3
    cut=.75*seed;end=2*seed
    def worldrot(z):return Rotation.from_euler('xyz',ar(z)[2:5]*[1,-1,1])
    body=worldrot(R['body']);reference=worldrot(R['body_ref'])
    qx,qy,qz,qw=(body*reference.inv()).as_quat()
    omega=ar(R['velocity'][3:6]);norm=float(np.linalg.norm(omega))
    ux,uy,uz=omega/norm
    h=qw*uz+ux*qy-uy*qx
    # q0.z is positive and the first half-angle never reaches pi/2.
    assert min(qz,h,qw)>0 and norm*end/2<pi/2
    # The frozen Q1 relative-frame source guards are many orders of
    # magnitude smaller than these explicit outward pads.
    guard=2e-6
    quat_upper_for_aux_check=asin(min(1.,sqrt(qx*qx+qy*qy+qz*qz)))+norm*end/2
    assert quat_upper_for_aux_check<.5
    zlo=cos(norm*end/2)*qz+sin(norm*cut/2)*h-guard
    yawlo=2*zlo*180/pi  # 2asin(|qvec|)/|qvec| >= 2 on this principal branch
    # With W at the active left main wheel radius, E_z analytic bound
    # is independent of the ODE states: CE_z >= -CE*sin(gamma) for
    # gamma positive below pi/2, since |cos(chi)| <=1.
    Lp=R['model_points'][0];bounds=R['root_bounds'][0]
    def radius(p):
        return float(np.linalg.norm(np.max(abs(ar(bounds[p])-ar(Lp[p])[:,None]),axis=1)))+2e-9
    ce=ar(Lp['E'])-Lp['C'];wc=ar(Lp['W'])-Lp['C']
    LL=np.linalg.norm(ce);Lpad=radius('C')+radius('E')
    wl=float(wc[0]/ce[0])
    ratioerr=(radius('C')+radius('W')+abs(wl)*Lpad)/(ce[0]-Lpad)
    gamma=atan2(-ce[2],ce[0]);gammaguard=2*Lpad/(np.linalg.norm(ce[[0,2]])-Lpad)+guard
    gm=gamma+R['gamma_rate']*cut+gammaguard
    assert 0<gamma-gammaguard<gm<pi/2 and 0<wl-ratioerr<1
    r0=R['end_wheels'][0]['radius']
    min_board_mm=1000*(r0-2e-9-(1-wl+ratioerr)*(LL+Lpad)*sin(gm)-.05-2e-9)
    assert min_board_mm>tid and yawlo>3
    rec=dict(route='R',node='R1',admission='已证本唯一有限几何目标与原窗不相容',finite_root_called=False,
        target_left_board_gap_mm=tid,t_domain_mm=[0,end],split_mm=cut,
        t_lower_segment=dict(t=[0,cut],left_gap_lower_mm=min_board_mm,left_gap_excess_mm=min_board_mm-tid),
        t_upper_segment=dict(t=[cut,end],log_yaw_lower_deg=yawlo,allow_deg=3,excess_deg=yawlo-3),
        guide_linear_only_deg=R['yaw_guide_deg_linear_R1'],Q1_yaw_margin_deg=R['window']['body_Z_positive_margin_deg'],
        w_center_ratio=wl,w_error=ratioerr,CE_length_m=LL,CE_error_m=Lpad,gamma_Rad=gamma,gamma_error_rad=gammaguard,
        quaternion0=[qx,qy,qz,qw],quat_lhs_coefficient=h,quat_extra_pad=guard,
        method='同一有限参考，2 qz 为对数偏航下界；原左主轮高度和 CPE 方向给整板高度下界。对 R1 原参数全段划分，无额外姿态、无求根、无区间盒。',source=parentsha)
    write('B_R1_有限几何原窗排除.json',json.loads(json.dumps(rec,default=lambda v:v.tolist())))
    print('R1',tid,min_board_mm,yawlo,'no finite root required')
for node in ['R1','R2','R3']:
    close_slot('root',node,'B/R1',parentsha,'R1有限目标排除' if node=='R1' else '依赖R1几何与承载，未开放')
