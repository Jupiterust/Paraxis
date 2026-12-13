from meter import *
from legacy import recovery,save_bound_usage,D
import numpy as np
import pickle,json,math
from scipy.spatial.transform import Rotation
A=read('A_物理键与窗口.json')
ar=np.asarray
def mx(v):return float(np.max(abs(ar(v)),initial=0.))
def j(x):
    def conv(y):
        if isinstance(y,np.ndarray):return y.tolist()
        if isinstance(y,np.generic):return y.item()
        raise TypeError(type(y))
    return json.loads(json.dumps(x,default=conv,ensure_ascii=False,allow_nan=False))
def pickle_out(name,value):
    f=BASE/name;tmp=f.with_suffix('.writing')
    with tmp.open('wb') as out:pickle.dump(value,out);out.flush();os.fsync(out.fileno())
    tmp.replace(f)
    return hx(f)
def reference(key):
    if key=='F0':
        v=obj(Path(D['S13']))
        return v['result']['axes_deg'],v['geometry']['theta'],v['result']['N16_deg'],v['geometry']['foot_R']
    if key=='F1':
        v=obj(Path(D['S06']))['info']
        return v['angles'],v['theta'],[x for f in v['foot'] for x in f['angle']],v['sole_R']
def pose_delta(st):
    y=ar(st['body']);o=ar(A['anchor_body'])
    f=lambda a:Rotation.from_euler('xyz',a[2:5]*[1,-1,1])
    return 1e3*(y-o)[[0,1,5]],(f(y)*f(o).inv()).as_rotvec()
def check(p,r,ctx,key,st,fc):
    """Original checks and numeric source guards. Nominal sign and uncertainty stay separate."""
    s=A['kinds'][key];frozen=ar(s['sole']);ref=reference(key)
    # Reuse the one stored N16 closed inversion in controls, not a second call.
    orig=p.m.foot_geometry
    p.m.foot_geometry=lambda *a,**kw:fc
    try:info=r.controls(ctx,st,True)
    finally:p.m.foot_geometry=orig
    sole=ar(st['stance']);R=ar(info['sole_R']);targets=ar(A['footorient'])
    pts=ar([v+ctx[-1][k]['board_poly_m']@t[:,:2].T-.05*t[:,2] for k,v,t in zip('LR',sole,R)])
    issue=[x for x in info['issues'] if x!='leg_margin_deg']
    # Transverse offsets take their physical source from the actual archived
    # frame. 0.1 micron is the signed numerical comparison tolerance; the
    # remaining 14 mm fixed-point closure error is separately bounded below.
    body,worldrot=pose_delta(st);gap=np.array([w['contact_gap_m'] for w in info['wheels']])
    srcshift=(sole-ar(A['kinds']['F0']['sole']))*1000
    if mx(sole-frozen)>1e-7 or mx(R-targets)>1e-8 or max(abs(pts[:,:,2].min(1)-(frozen[:,2]-.05)))>1e-7:issue.append('原世界足板')
    if max(abs(body))>20 or max(abs(worldrot))*180/np.pi>3:issue.append('原身位窗')
    if max(abs(srcshift[0]))>1e-7 or max(abs(srcshift[1]))>20+2e-12:issue.append('原世界足印窗')
    # Exact nominal whole surface point separation plus closure/roundoff bound.
    # Alpha geometry uses two circles, right angle Yaw and the 14mm map.
    # Keep the propagation ingredients and classify conservatively; separate hardware uncertainty.
    residual=float(st['closure_m']); t=ar(st['theta_deg']);leg=ar(st['motor_deg'])
    hips=ar(st['st']['hip']);pts_link=ar(st['st']['xyz'])
    oe=np.linalg.norm(pts_link[:,3]-hips,axis=1)
    ce=np.linalg.norm(pts_link[:,3]-pts_link[:,0],axis=1)
    sin_lo=float(np.min(st['st']['gg']['angle_sine']))
    if min(oe)<.6 or min(ce)<.5 or sin_lo<.5 or min(t.ravel())<79 or max(t.ravel())>101:issue.append('有界角误差传播适用性')
    # Frozen input is exact in the mathematical chart. Verify closed same
    # branch and conservative local differential amplification for source errors.
    var=float(residual+1e-9)
    err_deg=float(math.degrees(256*var))
    position_guard=64*var
    if min(gap)-position_guard<=0:issue.append('四轮严格正隙未证')
    qa=np.r_[*[ar(f.get('angle_deg',[np.nan]*2)) for f in fc]]
    if not np.isfinite(qa).all():issue.append('N16 原分支')
    compare=None;pass_ref=True
    if ref is not None:
        compare=dict(l=mx(leg-ref[0]),t=mx(t-ref[1]),n=mx(qa-ref[2]),r=mx(R-ref[3]))
        gate=1e-7 if key=='F0' else 1e-6
        pass_ref=max(compare['l'],compare['t'])<=gate and compare['n']<=1e-6 and compare['r']<=1e-8
    traj={}
    for w in (49,50,51):
        m=w-abs(leg);lo=m-err_deg;hi=m+err_deg
        traj[str(w)]=dict(nom=m,interval=np.c_[lo,hi],
                           verdict=['入窗' if l>=0 else '超窗' if h<0 else '未决' for l,h in zip(lo,hi)],
                           min_interval=[min(lo),min(hi)],angle_ok=bool(min(lo)>=0))
    N16=[{k:f.get(k) for k in ('q','angle_deg','resolution','space')} for f in fc]
    return dict(key=key,axes=A['axis'],original_angles=leg,theta=t,N16_deg=qa,hard_other=issue,
        R_sole=R,boards=pts,source_key=s,body_translation_mm=body,body_rotvec_rad=worldrot,
        foot_signed_XYZ_mm=srcshift,original_info=info,arches=traj,
        first50_fail_from_original_signed_order=[i for i,(val,a) in enumerate(zip(traj['50']['nom'],leg)) if val<-1e-7],
        history50_mapped_original_screen='按旧 geometry_margin.active_deg 先判，原始读数记录后取；非分支求解条件。',
        is50_closed_chart_source='实际只分离历史数学50检查，不影响theta、N16硬轴或闭式有向根',
        angle_error_deg=err_deg,position_guard_m=position_guard,
        error_inputs=dict(position_input_guard_m=1e-9,closed_loop_residual_m=residual,OE_lower_nominal_m=min(oe),
         CE_lower_nominal_m=min(ce),sine_lower_nominal=sin_lo,angle_envelope_rad_per_m=256,point_envelope=64,
         conditions='有限冻结值；源误差和局部支界验证单列，硬件待证'),
        wheels=info['wheels'],min_wheel_lower_mm=1000*(min(gap)-position_guard),ref_difference=compare,ref_pass=pass_ref,N16=N16)
def final_pkl(pack,key,st,fc):
    # f.neighbor points to the other f in the original collision proxy and
    # is irrelevant to the frozen statics; remove the cyclic audit reference.
    ff=[]
    for x in fc:
        h={k:v for k,v in x.items() if k!='f'}
        h['f']={k:v for k,v in x['f'].items() if k!='neighbor'}
        ff.append(h)
    return pickle_out(f'{pack}_{key}_同姿几何缓存.pkl',dict(st=st,fc=ff))
