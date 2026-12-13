"""Frozen parameters, restored E0 frame, and closed-form target chart."""
import numpy as np
from active_geometry import use_active_model,twist_trace
from legacy import module,save_bound_usage
from meter import *
def recovery():
    p,r,ve=module()
    use_active_model(p)
    m=p.m;df=m.df
    records=p.j(p.S1/'A0_签批附录34项指纹.json')['appendix'];fs={int(x['id']):Path(x['path']) for x in records}
    cfg=next(x for x in p.j(m.hp.u.PRIOR/'执行登记与输入指纹.json')['geometries'] if x['id']=='O7P7')
    bundle=m.hp.u.c.case_setup(cfg)
    spec=m.hp.jm.e.spec()
    anchors=p.j(fs[14])['proof']['rows'];hand=p.j(fs[15])
    orig=hand['paths']['L']['selected'][0]
    assert orig['frame_id'].endswith('/L/000') and orig['body_pose_original_m_rad']==[0.,0.,0.,0.,0.,.8]
    e0=p.j(p.S1/'逐帧/A_C_000.json')
    if np.max(abs(np.asarray(e0['geometry']['foot_R'])-np.eye(3)))>1e-10:raise ValueError('E0 plate transform')
    board=p.j(fs[33])['features']
    stock=p.j(Path(next(x for x in p.j(fs[34])['inputs'] if x.endswith('AA2_研究外形定义.json'))))['stock_mm']
    map0=p.j(fs[24])['maps'];seed={}
    for row in m.rows(fs[25]):
        if row['seed']!='N16':continue
        side=row['side'];j=int(side=='R');sig=1-2*j
        vec=lambda name:np.asarray(json.loads(row[name]))
        fit=map0[side]
        g={x:np.asarray(fit[x]) for x in ('u','aw','nw','oC','R_native_to_comp')}
        g['rail']=[(tag,np.asarray(pt),np.asarray(ax),lo,hi,rho,ri) for tag,pt,ax,lo,hi,rho,ri in fit['rail']]
        g.update(side=side,seed='N16',a=vec('crank_axes_math'),o=vec('drive_station_midpoints_m'),
                 physical_outward=vec('physical_drive_axis'),axis_sign=vec('theta_to_physical_sign'),
                 F=vec('fixed_F_comp_m'),branch=vec('E0_branch'),L=vec('L_eye_mm')*.001,rho_m=.024,
                 e=vec('output_crank_eye_E0_m')-vec('drive_station_midpoints_m'),stock=stock,width_mm=120.,
                 h_mm=24.,sole_points=np.asarray([[0.,sig*.030,-.030],[0.,-sig*.030,-.030]]))
        g['center']=g['o'].mean(axis=0);g['v']=np.cross(g['a'],g['e'])
        y=orig['actual'][side];sole=np.asarray(y['footplate']['R_world_from_local']);pos=np.asarray(y['footplate']['origin_world_m'])
        local=np.deg2rad(orig['paired_ankle_local_deg'][j])
        assert max(abs(local[[0,2]]))<1e-10
        roll,pitch,yaw=local
        g['e0_q']=np.asarray(e0['geometry']['feet'][j]['q'])
        assert np.max(abs(g['e0_q']-[pitch,sig*roll]))<1e-12
        _,origins,_=m.hp.u.c.d.m.ankle.axes_and_offset(np.deg2rad(orig['paired_ankle_local_deg']),m.hp.u.c.d.m.ankle.OPTIONS[4])
        ep=pos+sole@origins[j,1]
        R=sole@df.rx(roll)@df.ry(pitch)
        points=dict(y['joints_world_m'],O=y['ball_center_world_m'])
        g['neutral_joints']={k:R.T@(np.asarray(v)-ep) for k,v in points.items()}
        polygon=next(x for x in board if x['properties'].get('profile')=='HPT_slot32' and x['properties']['physical_leg']==side)
        g['board_poly_m']=np.asarray(polygon['geometry']['coordinates'][0][:-1])*.001
        ey,_=df.points(g['e0_q'],g,side)
        assert np.max(abs(ey-vec('plate_eyes_comp_m')))<1e-10
        assert abs((g['F']-g['oC'])@g['R_native_to_comp'][:,2]-.229)<1e-11
        seed[side]=g
    return p,r,ve,(cfg,bundle,spec,anchors,hand,seed)

def scalar(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x))
def jd(d):return json.loads(json.dumps(d,default=scalar,allow_nan=False))
