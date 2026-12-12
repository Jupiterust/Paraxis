from meter import *
from f_ctx import recovery,jd,save_bound_usage,twist_trace
import numpy as np
from scipy.spatial.transform import Rotation
a=read('A_两路线起点与锁定节点.json');f=a['F'];P=BASE/'A_两路线起点与锁定节点.json'
assert a['pass_F']
mx=lambda x:float(np.max(abs(np.asarray(x)),initial=0.))
with reserve('read','从归档E0恢复固定接口；原左右轴点须双侧数组；复核',digest(P),'F1 only',parent='A/F0'):
    p,r,version,ctx=recovery()
    write('B_F1_冻结接口注册.json',dict(E0_frame='C-L-balanced-2/L/000',source='阶段I A_C_000／装配归档 E0',
        old_initializer_failure='在研究求根前拦截了遗留被动扭簧 brentq，实现绕过旧信号；重读 F0 已在 1e-7° 原口径通过，写出时旧 JSON 转换入口拒绝 dict，失败记账。',
        calibration='E0 两侧 q、固定几何、板端挂点和 F 的偏差断言均已通过。无新 E0 回放，A 原源保留。'))
with reserve('explicit','F1',digest(P),'F1/左足原足印/右足零隙/四轮正隙',parent='A/F0'):
    try:
        y=np.asarray(f['start']);feet=np.asarray(f['F1_target_foot'])
        st=r.state_general(ctx,y,feet)
        zz=st is not None
        info=r.controls(ctx,st,True) if zz else dict(regular=False,issues=['闭环'])
        issues=list(info['issues'])
        detail={}
        if zz:
            stpoints=np.asarray(st['st']['xyz'])
            z=np.asarray(st['stance']);R=np.asarray(info['sole_R']);req=np.asarray(f['sole_rot']);ref0=np.asarray(f['body_reference_B1_start'])
            refdel=1000*(np.asarray(info['body'])-ref0)[[0,1,5]]
            rr=lambda pose:Rotation.from_euler('xyz',np.asarray(pose)[2:5]*[1,-1,1])
            ge=(rr(info['body'])*rr(ref0).inv()).as_rotvec()*180/np.pi
            if mx(z-feet)>1e-7 or mx(R-req)>1e-8:issues.append('两足预登记位置／朝向闭合')
            pts=np.asarray([e+ctx[-1][side]['board_poly_m']@r0[:,:2].T-.05*r0[:,2]
                            for side,e,r0 in zip('LR',z,R)])
            if mx(pts[:,:,2])>1e-7:issues.append('全足材料面地面')
            if mx(refdel)>20-1e-6 or mx(ge)>3-1e-6:issues.append('机身B1(0)参考窗')
            minwheel=min(w['contact_gap_m'] for w in info['wheels'])
            if minwheel<=1e-7:issues.append('四轮正隙待证')
            mv=(z-np.asarray(f['start_foot']))*1000
            if mx(mv[0])>1e-6 or mx(mv[1])>20-1e-6 or abs(mv[1,0])<15.9999:issues.append('旧足印／空中右足窗')
            geo_angle=np.asarray(info['angles']);tha=np.asarray(info['theta'])
            arm=np.linalg.norm(stpoints[:,[0,1]]-np.asarray(st['st']['hip'])[:,None,:],axis=2)
            top=int(np.argmax(abs(geo_angle)))
            detail=dict(whole_board_z_m=pts[:,:,2],material_points_world_m=pts,
                body_drift_mm=refdel,rotation_log_deg=ge,sole_offset_mm=mv,
                full_joint_points_m=stpoints,hip_m=st['st']['hip'],local_root=st['st']['gg'].get('pose'),
                max_leg_axis=('L' if top<4 else 'R')+'_M'+str(top%4+1),
                max_leg_angle_deg=geo_angle[top],theta_deg=tha,min_wheel_gap_mm=1000*minwheel,
                radial_ray_lengths_m=arm,closure_m=st['closure_m'],kinematics_via='同一原装配支；无旧扭簧求解，解析OE轴Yaw闭合')
        out=dict(route='F',node='F1',check_scope='唯一目标解析回放',ready=not issues,issues=issues,info=info,details=detail,
            tool_versions=version,pose_attempted_m_rad=f['start'],target_foot_world_m=f['F1_target_foot'],
            constraints='腿轴49°，θ90°±10°，N16原曲柄分支，水平足板，左足印冻结，四轮正隙',
            task_ref='F1 B1(s=0) 左足固定，右足+16 mm，整板从5 mm至0 mm',
            freeze_sha=digest(P),harmonics=twist_trace)
        write('B_F1_唯一目标几何.json',jd(out))
        print('F1',issues,info.get('angles'),info.get('theta'),info.get('sole_gap_m'))
    finally:save_bound_usage('B_F1_恢复实际读取依赖指纹.json')
