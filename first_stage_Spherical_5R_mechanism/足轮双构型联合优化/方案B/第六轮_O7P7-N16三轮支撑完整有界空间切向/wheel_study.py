"""Signed sensitivities of the same ring, hub and side projection rows."""
from collections import Counter
from audit_domains import *
from scipy.spatial.transform import Rotation

EZ=np.eye(3)[2]
EY=np.eye(3)[1]
LEFT_KEYS=[8,74,9,75]
GRID=1024
PAD=2e-8

class WheelLedger:
    def __init__(self):
        self.feature=Counter()
        self.rows=Counter()
        self.pieces=Counter()
        self.started=time.perf_counter()
        self.f=(OUT/'C_特征尝试.jsonl').open('w',encoding='utf8')
        self.w=(OUT/'C_逐行处理.jsonl').open('w',encoding='utf8')
    def take(self,pair,ix,features):
        assert sum(self.feature.values())+len(features)<=123000
        self.feature[pair]+=len(features)
        for tag in features:
            self.f.write(json.dumps([pair,ix,tag],ensure_ascii=False)+'\n')
    def sweep(self,domain,piece,version,keys):
        assert time.perf_counter()-self.started<3600
        assert len(keys)==413 and sum(self.rows.values())+len(keys)<=317184
        for key in keys:
            self.rows[domain]+=1
            self.w.write(json.dumps([domain,piece,version,key],ensure_ascii=False)+'\n')

def xs(e,i):
    J=e['nmap'][i]
    side='LR'[i]
    seed=next(x for x in e['ap']['appendix'] if int(x['id'])==25)
    spec=next(row for row in csv.DictReader(e['r'].t(seed['path'],'N16冻结曲柄中心、眼距、横向向量').splitlines()) if row['seed']=='N16' and row['side']==side)
    origin=np.array(json.loads(spec['drive_station_midpoints_m']))
    crank=origin+J['arms']
    eye=J['eyes']
    dv0=J['curve']*(J['G'][:,0]/J['B'])[:,None]
    dv1=J['eye_vel']
    R=(Rotation.from_rotvec([0,0,e['p'][3][i]])*Rotation.from_euler('y',J['pitch'])).as_matrix()
    E=e['p'][2][i]['E']
    W=R.T@(e['p'][2][i]['W']-E)
    axis=R.T@e['q']['end_wheels'][2*i]['axis']
    assert np.max(abs(axis+EY))<1e-11
    return dict(eye=eye,crank=crank,dv0=dv0,dv1=dv1,wheel=W,axle=axis,R=R,E=E)

def cyl(sample,W,ax,R,r,half):
    delta=np.asarray(sample)-W
    h=delta@ax
    vr=delta-h[:,None]*ax
    rad=np.linalg.norm(vr,axis=1)
    # Point projection onto the Cartesian product of a radial annulus
    # and a closed axial interval. Only at radial zero are projections
    # of the annulus multivalued. The archived rod excludes this case.
    assert min(rad)>1e-5
    ra=np.clip(rad,r,R)
    ha=np.clip(h,-half,half)
    dr=rad-ra
    dh=h-ha
    D=np.hypot(dr,dh)
    assert min(D)>1e-5
    normal=(dh[:,None]*ax+dr[:,None]*vr/rad[:,None])/D[:,None]
    return h,rad,D,normal

def rings(e,ld,side,geo):
    data=[]
    i='LR'.index(side)
    for row_i,row in enumerate(e['q']['N16_proxies'][i]['space']['by_pair_axis']):
        tag=row['obstacle']
        if tag not in ('主轮胎环','主轮轮毂') or row['piece']!='杆轴中心线':
            continue
        rod=row['rod']-1
        key=f'{side}/中心线代理/{row_i}/杆轴中心线/{rod+1}/{tag}'
        if tag=='主轮胎环':R,r,half=.08350718781016766,.038,.014
        else:R,r,half=.038,0.,.01825
        frames=np.arange(GRID+1)/GRID
        a,b=geo['crank'][rod],geo['eye'][rod]
        va,vb=geo['dv0'][rod],geo['dv1'][rod]
        pts=a+frames[:,None]*(b-a)
        dpts=va+frames[:,None]*(vb-va)
        for j in range(GRID+1):
            ld.take(key,j,('半径下界','半径上界','轴负端','轴正端','最近乘积特征'))
        ht,rd,D,N=cyl(pts,geo['wheel'],geo['axle'],R,r,half)
        win=row['sample']
        assert abs(D[win]*1000-row['signed_sample_mm'])<3e-10
        assert np.max(abs(pts[win]*1000-row['point_comp_mm']))<1e-10
        aindex=np.flatnonzero(D<=min(D)+2*PAD)
        per=np.einsum('ij,ij->i',N,dpts)
        samples=[]
        for j in aindex:
            feat=[]
            if rd[j]<r+PAD and r>0:feat.append('内壁')
            if rd[j]>R-PAD:feat.append('外壁')
            if ht[j]<-half+PAD:feat.append('负端面')
            if ht[j]>half-PAD:feat.append('正端面')
            # Away from the singular annular center, the projection
            # formula has bounded radial unit-vector variation. The
            # sampled input used PAD from upper local source bounds in
            # A and the previous C error propagation.
            err=8*PAD*(1/max(rd[j]-PAD,1e-5)+1/max(D[j]-PAD,1e-5))*np.linalg.norm(dpts[j])+3e-6
            samples.append(dict(ordinal=int(j),t=float(frames[j]),features=feat,axial_m=ht[j],radial_m=rd[j],normal_comp=N[j],
                 rate_per_pitch_m=[per[j]-err,per[j]+err],d_m=D[j]))
        d0=min(x['rate_per_pitch_m'][0] for x in samples)
        d1=max(x['rate_per_pitch_m'][1] for x in samples)
        assert tag!='主轮轮毂' or r==0
        ell=np.linalg.norm(b-a);sub=ell*1000/(2*GRID)
        assert abs(sub-row['uncertainty_mm'])<1e-9
        data.append(dict(key=key,physical_side=side,rod=rod+1,obstacle=tag,source_id=row_i,
            comp_origin_world_m=geo['E'],comp_to_world=geo['R'],wheel_center_comp=geo['wheel'],axis_comp=geo['axle'],
            radii_m=[r,R],half_width_m=half,source_sample=win,rod_endpoints_comp_m=[a,b],endpoint_relative_velocity_per_pitch_m=[va,vb],
            all_samples_examined=1025,minimum_excluded_radial_coord_m=min(rd),
            possible_active=samples,nominal_sampling_distance_mm=row['signed_sample_mm'],
            uncut_mathematical_distance_bracket_mm=[row['lower_mm']-PAD*1000,row['signed_sample_mm']+PAD*1000],
            sampling_deduction_mm=sub,sampling_deduction_rate=0.,guard_mm=.00005,
            fixed_margin_lower_mm=row['lower_mm']-.00005,derivative_d_per_pitch_m=[d0,d1],
            proof='闭轴向区间×圆环/圆盘投影。内外壁、两端和活动棱边用同一投影公式。轴线奇点由径向下界排除，误差内全部并列样本取最不利包络。轮相位绕轴转动保持这两个代理不变；车轮中心、转向随CPE刚体运动，在共动坐标消去刚体共同速度。',
            actual_entity='数学胎环/无孔实心轮毂代理；实物漏项、轴承孔和外形仍待核。'))
    assert len(data)==4
    return data

def side_bound(e,ld,side,geo):
    i='LR'.index(side)
    payload=e['q']['N16_proxies'][i]['space']
    axis=-geo['axle'] # Frozen projection uses CPE +Y (as saved in the installation model).
    data=[]
    for j,rod in enumerate(payload['crossing']):
        w=geo['crank'][j]-geo['wheel']
        d=geo['eye'][j]-geo['crank'][j]
        v0=geo['dv0'][j];v1=geo['dv1'][j]
        eps=rod['side']
        def radial(a):
            return a-(a@axis)*axis
        for m in rod['material']:
            radius=.038 if m['component']=='轮毂' else None
            half=.01825 if radius else .014
            for f,interval in enumerate(m['t_intervals']):
                for zz,n in enumerate(interval):
                    ld.take(side+'/整杆分侧代理',f'{j}/{m["component"]}/{f}/{zz}',('固定材料端','内径投影边','外径投影边'))
                    pt=w+n*d
                    rw=radial(pt)
                    vel=(1-n)*v0+n*v1
                    kind='固定杆端'
                    if abs(n)>1e-12 and abs(n-1)>1e-12:
                        rr=np.linalg.norm(rw)
                        assert min(abs(rr-r0) for r0 in (.038,.08350718781016766))<1e-10
                        kind='投影圆内径' if abs(rr-.038)<1e-9 else '投影圆外径'
                        piv=rw@radial(d)
                        assert abs(piv)>1e-4
                        tprime=-rw@radial(vel)/piv
                    else:
                        tprime=0.
                        rr=np.linalg.norm(rw)
                        assert min(abs(rr-r0) for r0 in (.038,.08350718781016766))>2*PAD
                        piv=None
                    sg=eps*axis
                    data.append(dict(rod=j+1,component=m['component'],interval=f,source_end=zz,t=n,radial_m=rr,kind=kind,
                        directed_normal=sg,margin_mm=(pt@sg-half)*1000,material_relative_rate_per_pitch_m=vel,
                        root_pivot_m2=piv,active_t_rate_per_pitch_rad=tprime,
                        derivative_d_per_pitch_m=(vel+tprime*d)@sg))
    floor=min(a['margin_mm'] for a in data)
    assert abs(floor-payload['min_side_mm'])<1e-8,(side,floor,payload['min_side_mm'])
    pick=[a for a in data if a['margin_mm']-floor<=.002]
    # Error in the axial signed projection plus radial root location.
    # Projection derivatives are protected by the smallest nonzero
    # crossing denominator. Other samples are excluded by margin gap.
    dp=min(abs(a['root_pivot_m2']) for a in pick if a['root_pivot_m2'] is not None)
    assert dp>.005
    guard=5e-5
    coeff=[min(a['derivative_d_per_pitch_m'] for a in pick)-guard,max(a['derivative_d_per_pitch_m'] for a in pick)+guard]
    return dict(key=side+'/整杆分侧代理',physical_side=side,rod='两根原杆',obstacle='原分侧面',
          source_plane_origin_comp_m=geo['wheel'],axis_comp=axis,sampling_deduction_mm=0.,sampling_deduction_rate=0.,
          half_width_m=[.014,.01825],fixed_margin_lower_mm=floor-.00005,all_piece_endpoints=data,possible_active=pick,
          derivative_d_per_pitch_m=coeff,error_guard_per_pitch_m=guard,
          proof='n·(v_x−v_W)+n′·(x−W)在世界系保留，n′=ω_CPE×n。换入同一刚体局部系，共同转动和中心速度抵消。投影截点用径向等式微分求 t′，保留 t′(眼心差)。两根杆按其原有向轴分别验收。有效上界取最差活动端。')

def execute(e,ledger):
    result=[]
    for s in 'LR':
        g=xs(e,'LR'.index(s))
        rr=rings(e,ledger,s,g); sr=side_bound(e,ledger,s,g)
        result.extend([*rr,sr])
    assert len(result)==10
    out('C_胎环轮毂与整杆分侧同源导数.json',result)
    return result
