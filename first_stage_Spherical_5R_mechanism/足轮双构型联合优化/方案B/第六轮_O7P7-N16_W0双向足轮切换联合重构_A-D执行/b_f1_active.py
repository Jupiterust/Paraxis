from meter import *
from legacy import module,save_bound_usage
from active_geometry import use_active_model,twist_trace
import numpy as np
from scipy.spatial.transform import Rotation
a=read('A_两路线起点与锁定节点.json');f=a['F']
P=BASE/'A_两路线起点与锁定节点.json'
assert a['pass_F'] and read('B_R1_有限几何原窗排除.json')['node']=='R1'
def mx(x):return float(np.max(abs(np.asarray(x)),initial=0.))
with reserve('read','F1 主动几何旁路旧扭簧并关闭隐式求解',digest(P),'F1 original model',parent='A/F0'):
    p,r,version=module();use_active_model(p)
with reserve('explicit','F1',digest(P),'初始化同键 E0，无旧扭簧或物理根',parent='A/F0'):
    ctx=p.context()
    assert len(ctx[-1])==2
with reserve('explicit','F1',digest(P),'F0同键回归，无新姿态',parent='A/F0'):
    f0=r.state_general(ctx,np.asarray(f['start']),np.asarray(f['start_foot']))
    assert f0 is not None
    ref=p.phase2_key('L','80')
    assert mx(np.asarray(f0['motor_deg'])-ref['result']['axes_deg'])<1e-7
    assert mx(np.asarray(f0['theta_deg'])-ref['geometry']['theta'])<1e-7
    assert mx(np.asarray(f0['stance'])-f['start_foot'])<1e-12
    write('B_F0_主动解析几何原键回归.json',p.m.val(dict(ok=True,angle_error_deg=mx(np.asarray(f0['motor_deg'])-ref['result']['axes_deg']),
         theta_error_deg=mx(np.asarray(f0['theta_deg'])-ref['geometry']['theta']),source_body=f['start'],harmonics=twist_trace)))
with reserve('explicit','F1',digest(P),'F1/左足原足印/右足零隙/四轮正隙',parent='A/F0'):
    try:
        y=np.asarray(f['start']);feet=np.asarray(f['F1_target_foot'])
        st=r.state_general(ctx,y,feet)
        info=r.controls(ctx,st,True) if st is not None else dict(regular=False,issues=['闭环'])
        issues=list(info['issues'])
        if st is not None:
            z=np.asarray(st['stance'])
            R=np.asarray(info['sole_R'])
            req=np.asarray(f['sole_rot'])
            y0=np.asarray(f['body_reference_B1_start'])
            refdel=1000*(np.asarray(info['body'])-y0)[[0,1,5]]
            rr=lambda pose:Rotation.from_euler('xyz',np.asarray(pose)[2:5]*[1,-1,1])
            ge=(rr(info['body'])*rr(y0).inv()).as_rotvec()*180/np.pi
            error_foot=mx(z-feet);error_orientation=mx(R-req)
            if error_foot>1e-7 or error_orientation>1e-8:issues.append('两足预登记位置／朝向闭合')
            # Checks based on actual material extrema; use original A board plane.
            xy=np.asarray([[-.15,.05,-.05],[.03,.05,-.05],[.03,-.05,-.05],[-.15,-.05,-.05],
                [-.15,-.016,-.05],[-.13,-.016,-.05],[-.13,.016,-.05],[-.15,.016,-.05]])
            feet_world=np.array([x+xy@r0.T for x,r0 in zip(z,R)])
            if mx(feet_world[:,:,2])>1e-7:issues.append('足板全有效材料地面')
            if mx(refdel)>20-1e-6 or mx(ge)>3-1e-6:issues.append('机身B1(0)参考窗')
            minwheel=min(w['contact_gap_m'] for w in info['wheels'])
            if minwheel<=1e-7:issues.append('四轮正隙待证')
            mv=(z-np.asarray(f['start_foot']))*1000
            if mx(mv[0])>1e-6 or mx(mv[1])>20-1e-6 or abs(mv[1,0])<15.9999:issues.append('旧足印／空中右足窗')
            # Keep native assembly sign as reported by the original replay.
            info.update(material_points_world_m=feet_world,window_body_offset_mm=refdel,rotation_log_deg=ge,
                        sole_offset_mm=mv,sameroot_error_foot_m=error_foot,sole_R_error=error_orientation)
        out=dict(route='F',node='F1',check_scope='签批唯一目标的解析复放，无物理根',ready=not issues,issues=issues,
              info=info,tool_versions=version,input_ref='A_两路线起点与锁定节点.json::F',
              pose_attempted_m_rad=f['start'],target_foot_world_m=f['F1_target_foot'],freeze_sha=digest(P),harmonics=twist_trace)
        write('B_F1_唯一目标几何.json',p.m.val(out))
        print('F1',issues,info.get('angles'),info.get('theta'),info.get('sole_gap_m'))
    finally:save_bound_usage('B_F1_实际读取依赖指纹.json')
