"""Same-point geometric sensitivity and all-window scale bounds."""
from a_family import *
from scipy.spatial.transform import Rotation

INSTALL=BASE/'第六轮_CPE指定安装区高置同轴双驱动联合优化'
DIFF=BASE/'第六轮_O7P7双电机并联差动主动足踝候选'
CROSS=BASE/'第六轮_O7P7高置同轴跨轮双杆结构对照'
EY=np.eye(3)[1]
EZ=np.eye(3)[2]
PAD_M=2e-8
GRID=1024
GUARD_MM=.0003

def vs(v):
    return np.asarray(v,dtype=float)

def inside_polygon(x,poly):
    p=vs(poly)
    q=np.roll(p,-1,axis=0)
    diff=q-p
    t=np.clip(np.sum((x-p)*diff,axis=1)/np.sum(diff**2,axis=1),0,1)
    edge_dist=float(min(np.linalg.norm(x-p-t[:,None]*diff,axis=1)))
    frac=np.zeros(len(diff))
    mask=(p[:,1]>x[1])!=(q[:,1]>x[1])
    frac[mask]=(x[1]-p[mask,1])/diff[mask,1]
    hit=mask & (x[0]<(p[:,0]+frac*diff[:,0]))
    return sum(hit)%2==1,edge_dist

def projection_cylinder(p,primitive):
    label,o,n,l,h,r,inner=primitive
    o,n=vs(o),vs(n)
    d=p-o
    axial=d@n
    radial=d-axial*n
    s=np.linalg.norm(radial)
    assert abs(np.linalg.norm(n)-1)<1e-12 and inner==0
    assert s>0
    pc=o+np.clip(axial,l,h)*n+min(s,r)*radial/s
    dd=p-pc
    distance=np.linalg.norm(dd)
    assert distance>0
    return distance,dd/distance,pc,[axial,s]

def proxy_inputs(env):
    r=env['r']
    geo=r.j(INSTALL/'A_安装模型.json','CPE有限圆柱数组：名称、中心轴、端部区间和半径')
    r.b(INSTALL/'cpe_drive.py','存档obstacle_list/min_witness和原采样修正定义')
    r.b(DIFF/'differential.py','圆柱SDF、板眼刚体变换及14 mm偏置')
    r.b(CROSS/'cross_geometry.py','A板有槽轮廓外挤实体代理')
    ap=next(x for x in env['ap']['appendix'] if int(x['id'])==33)
    board=r.j(ap['path'],'左右A板投影连通轮廓与真实材料边界')
    return geo,board

def key(side,j,row):
    return f"{side}/中心线代理/{j}/{row['piece']}/{row['rod']}/{row['obstacle']}"

def sensitive(env):
    q=env['q']
    C=env['fit']['physical_24_coeff']
    gm,board=proxy_inputs(env)
    lookup={}
    out=[]
    for i,side in enumerate('LR'):
        n=env['nmap'][i]
        # Each eye is a point on the physical sole. The CPE computation
        # frame has origin E and basis Rz(χ)Ry(pitch), as in n16_model.
        pitch=n['pitch']
        comp_rot=(Rotation.from_rotvec([0,0,env['point'][3][i]])*Rotation.from_euler('y',pitch)).as_matrix()
        root=env['point'][2][i]['E']
        seed_item=next(x for x in env['ap']['appendix'] if int(x['id'])==25)
        spec=next(row for row in csv.DictReader(env['r'].t(seed_item['path'],'N16曲柄中心用于同点杆眼重建').splitlines()) if row['side']==side and row['seed']=='N16')
        centers=vs(json.loads(spec['drive_station_midpoints_m']))
        crank=centers+n['arms']
        eye=n['eyes']
        cs_theta=n['G'][:,0]/n['B']
        crank_coeff=n['curve']*cs_theta[:,None]
        eye_coeff=n['eye_vel']
        native=next(x for x in board['features'] if x['properties']['physical_leg']==side and x['properties']['profile']=='HPT_slot32')
        poly=vs(native['geometry']['coordinates'][0][:-1])*.001
        rails={v[0]:v for v in gm['maps'][side]['rail']}
        for j,row in enumerate(q['N16_proxies'][i]['space']['by_pair_axis']):
            obstacle=row['obstacle']
            if obstacle not in rails and not (obstacle=='A板' and row['piece']=='杆轴中心线'):
                continue
            rod=row['rod']-1
            stem=key(side,j,row)
            p0=(crank if row['piece']=='杆轴中心线' else centers)[rod]
            p1=(eye if row['piece']=='杆轴中心线' else crank)[rod]
            v0=(crank_coeff if row['piece']=='杆轴中心线' else np.zeros_like(crank_coeff))[rod]
            v1=(eye_coeff if row['piece']=='杆轴中心线' else crank_coeff)[rod]
            s0=row['sample']
            px=p0+(s0/GRID)*(p1-p0)
            assert max(abs(px*1000-vs(row['point_comp_mm'])))<1e-9,stem
            length=float(np.linalg.norm(p1-p0))
            correction=length*1000/(2*GRID)
            allowance=float(row['shape_proxy_outer_radius_mm'])
            assert allowance==0 and abs(correction-row['uncertainty_mm'])<1e-9
            assert abs(row['lower_mm']-(row['signed_sample_mm']-correction))<1e-10
            if obstacle=='A板':
                py=Rotation.from_euler('y',-pitch).as_matrix()
                P0=p0@py
                P1=p1@py
                inside,edge=inside_polygon(P1[:2],poly)
                assert inside and edge>PAD_M*4 and P0[2]>P1[2]+PAD_M*4 and abs(P1[2]+.03)<1e-12
                assert s0==GRID and abs(row['signed_sample_mm']-12.)<1e-9
                # The top plane is z=-42 mm and the rod ends at a point
                # rigidly attached to the plate at z=-30 mm. Every t<1
                # has strictly larger vertical lower bound. Top projection
                # lies in surviving material (not in the slot).
                dn=[0.,0.]
                sample_range=[s0]
                source=dict(kind='A板槽形外挤上面',plate_top_m=-.042,plate_bottom_m=-.050,
                    foot_chart_ends_m=[P0,P1],inside_edge_separation_m=edge,
                    exact_nominal_mathematical_distance_mm=12.,
                    closest_coordinate_system='旋转后的水平足板系',
                    closest_obstacle_m=[*P1[:2],-.042],normal_obstacle_to_rod_local=EZ,
                    obstacle_omega='足板世界偏航率×世界竖直；俯仰、横滚均为零',
                    rod_endpoint_v_equals='足板眼心与投影点同属S。其速度差为同一角速度×12 mm竖直向量；投影到法向恒为0',
                    witness='整段在板顶面之上；杆端投影在有效材料内部且唯一。垂距12 mm及半采样扣减沿切向均不变。')
                dist=[12.,12.]
            else:
                prim=rails[obstacle]; data={}
                near=list(range(max(0,s0-8),min(GRID,s0+8)+1))
                for h in near:
                    tau=h/GRID
                    d,normal,obst,hs=projection_cylinder(p0+tau*(p1-p0),prim)
                    data[h]=(d,normal,obst,hs)
                d0,dvec,obs,hs=data[s0]
                assert abs(1000*d0-row['signed_sample_mm'])<1e-8,(stem,d0,row)
                # Projection to a convex solid has a unique projected
                # point. Its distance restricted to the entire segment is
                # convex. Once a sample exceeds the archived best by the
                # propagated guard, the samples farther out on that side
                # cannot be active, since the nominal discrete slopes are
                # nondecreasing. All potentially active samples are retained.
                outside=2*PAD_M
                assert near[0]==0 or data[near[0]][0]-d0>outside
                assert near[-1]==GRID or data[near[-1]][0]-d0>outside
                sample_range=[h for h,(d,*rest) in data.items() if d-d0<=outside]
                ds=[]
                for h in sample_range:
                    tau=h/GRID
                    d,nn,_,_=data[h]
                    vel=(1-tau)*v0+tau*v1
                    mid=float(nn@vel)
                    # Projection onto a fixed convex set is firmly
                    # nonexpansive (I-P as well). The original scalar
                    # endpoint guard here allows the error of both source
                    # endpoints and the immobile proxy, inflated by >10x
                    # over floating reconstruction. Direction normalization
                    # /d and derivative of the archived shaft map are guarded.
                    err=4*PAD_M*np.linalg.norm(vel)/(d-PAD_M)+3e-6
                    ds.append([mid-err,mid+err])
                dn=[min(x[0] for x in ds),max(x[1] for x in ds)]
                # Actual continuous minimum lies between sample-based
                # lower bound (unit Lipschitz) and the nominal sample.
                dist=[row['lower_mm']-PAD_M*1000,row['signed_sample_mm']+PAD_M*1000]
                source=dict(kind='有限实心圆柱',primitive=prim,closest_coordinate_system='CPE计算系',
                    sampled_closest_obstacle_m=obs,normal_obstacle_to_rod_local=dvec,axial_radial_m=hs,
                    sampled_candidates=sample_range,other_samples_excluded_by_convexity=True,
                    nominal_checked_samples=near,derivative_per_pitch_rad_m=ds,
                    fixed_witness_relative_velocity_per_pitch_rad_m=(1-s0/GRID)*v0+(s0/GRID)*v1,
                    obstacle_omega='同侧CPE刚体角速度；在CPE计算系中位置静止',
                    witness='固定采样坐标的速度参与原min表达式；端部或边缘以凸实体唯一投影取法向，潜在并列取最小导数。整段连续最近点仅登记距离界。')
            assert (i==0 or max(abs(C[15+3*i]))<1e-15)
            # At Q1 right CPE+plate relative pitch is exactly stationary by
            # K012. Left exact pitch-rate enclosure: u_gamma coefficients
            # via left closure, with small steering correction T dependence.
            # These generous coefficient guards also bound archived source-map
            # and n16 transmission floating errors.
            if i==0 and obstacle!='A板':
                pitch_iv=[env['mg'].I(v,1e-7) for v in C[15]]
            else:
                pitch_iv=[env['mg'].I(0)]*3
            dn_iv=iv.mpf(dn)
            coeff=[env['mg'].span(-1000*dn_iv*v) if (i==0 and obstacle!='A板') else [0.,0.] for v in pitch_iv]
            partial=dict(row=stem,side=side,rod=rod+1,obstacle=obstacle,source_index=j,
                 chart_origin_world_m=root,chart_rotation_world=comp_rot,rod_material_parameter=[0,1],
                 eye_centers_comp_m=[p0,p1],eye_centers_world_m=np.stack([p0,p1])@comp_rot.T+root,
                 v_material_rel_coeff_per_pitch_rad_m=[v0,v1],sample_ordinal=s0,sample_t=s0/GRID,
                 samples_possibly_active=sample_range,math_distance_mm=dist,proxy_sample_signed_mm=row['signed_sample_mm'],
                 prior_lipschitz_correction_mm=correction,other_radius_mm=allowance,
                 registered_margin_lower_mm=row['lower_mm']-.00005,
                 correction_derivative_mm=0.,additional_guard_mm=.00005,entity_gap='未证',
                 source=source,approach_affine_coeff_bounds=coeff,active_sample_pad_m=PAD_M,
                 exact_zero=(i==1 or obstacle=='A板'))
            out.append(partial);lookup[stem]=partial
    assert all(f"L/中心线代理/{j}/" in '\n'.join(lookup.keys()) for j in [6,7,30,68,69,96])
    return lookup,out

def raw_rows(env,cs,z):
    return env['mg'].window_rows(env['point'],env['k'],env['q'],env['reference'],
                         env['obj'],env['eq'],env['nmap'],{n:pair[0] for n,pair in cs.items()},z)

def center_bounds(env,u):
    # Returns the affine rates required by the exact old rule. For linear
    # coefficient readback use zero extra interval width at the column;
    # mpmath source uncertainty and the old fixed rate guard are retained
    # through the operative H bounds rather than added repeatedly.
    p=env['point']
    v,d=env['old'].explicit(p,env['k'],env['q'],u)
    g=env['old'].jlog(p[-1])
    metrics=env['fit']['metric_coeff']
    X=env['old'].columns(p,env['k'],env['q'])[2]@u
    return dict(feet_rate_bounds_m=[[[x,x] for x in a['E']] for a in d],
       body_rate_bounds_m=[[x,x] for x in v[:3]],log_rate_bounds_deg=[[x,x] for x in np.rad2deg(g@u[3:])],
       metrics_bounds=[[x,x] for x in X])

def h_eval(env,lookup,cs,intervals):
    rows=raw_rows(env,cs,intervals)
    results={}
    for w in rows:
        name=w['direction']
        if w['category']!='内部':
            w.update(new_consumption_upper=None,new_quarter_limit_mm=None,replacement='沿用原分类')
            continue
        ab=cs[name][1]
        g=lookup.get(w['row'])
        c=w['consumption_upper']
        if g is not None:
            if ab is None:
                pitch=abs(env['old'].explicit(env['point'],env['k'],env['q'],cs[name][0])[0][15])
                bounds=g['source'].get('derivative_per_pitch_rad_m',[[0,0]])
                coef=0. if g['exact_zero'] else -1000*min(v[0] for v in bounds)*(pitch+1e-7)
            else:
                coef=sum(g['approach_affine_coeff_bounds'][j][1]*v for j,v in enumerate([1,*ab]))
            c=min(c,coef)
        hc=w['margin_lower']/(4*c) if c>0 else None
        w.update(new_consumption_upper=c,new_quarter_limit_mm=hc,replacement='同一原行有符号界' if g is not None else '沿用原界')
    for name in cs:
        cur=[r for r in rows if r['direction']==name and r['category']=='内部']
        summary=[]
        for label in ('quarter_limit_mm','new_quarter_limit_mm'):
            sorts=sorted((r[label],r['row']) for r in cur if r[label] is not None)
            H=min(.5,sorts[0][0])
            summary.append(dict(H=H,control=[key for x,key in sorts if x-H<1e-11],
                               second=[(x,key) for x,key in sorts if x-H>=1e-11][:4]))
        assert summary[1]['H']>=summary[0]['H']
        results[name]=summary
    return rows,results
