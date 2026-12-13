"""Read-only final mathematical review of the third SolidWorks delivery."""

import csv
import json
from collections import Counter
from dataclasses import asdict, replace
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, coo_matrix, vstack
from scipy.spatial import ConvexHull

import paraxis_e5_review_supplement as e5
import paraxis_stage_d_caster as caster
import paraxis_stage_e_level as level
import paraxis_staged_foot as foot
from paraxis_stage_e_common import OUT, read_json, read_table, signature


CAD = OUT/'SolidWorks_第三轮实体边界'
TARGET = OUT/'第五轮最终数学回读'
MU = .45
EDGE = .005
CAP = 11.16


def dump(name, data):
    (TARGET/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False,
                                       default=lambda x:x.tolist()),encoding='utf-8')


def table(name, rows):
    columns=list(dict.fromkeys(k for r in rows for k in r))
    with (TARGET/name).open('w',encoding='utf-8-sig',newline='') as fd:
        writer=csv.DictWriter(fd,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def native_audit():
    measure=read_json(CAD/'E5_交付验收记录.json')
    guards=read_json(CAD/'E5_源CAD_SHA256.json')
    hashes=[dict(path=p,prior=h,now=signature(Path(p))) for p,h in guards.items()]
    assert all(r['prior']==r['now'] for r in hashes)
    table('原CAD指纹复核.csv',hashes)
    with ZipFile(CAD/'Paraxis_E5_SolidWorks第三轮原生研究包.zip') as z:
        assert z.testzip() is None
    active=read_table(CAD/'E5_八主动角与轴线.csv')
    hinges=read_table(CAD/'E5_关节点轮心与方向.csv')
    ground=read_table(CAD/'E5_实体净空与数学差.csv')
    swing=read_table(CAD/'E5_原生本体扫掠.csv')
    output=read_table(CAD/'E5_同帧球面输出原生读回.csv')
    pair=read_table(CAD/'E5_逐对净距最近点与交体.csv')
    assert all(not r[k] for r in active for k in ('mechanical_stop_deg','software_limit_deg','encoder_zero_deg'))
    first={}
    for scope,a,b,key in [('SweepSegment','L.sole','L.main_wheel','left_foot'),
                          ('SweepRight','R.sole','R.main_wheel','right_foot'),
                          ('SweepHorizontalUpper','body_track','L.G2_L1','beam')]:
        ids=sorted({int(r['id'].split('_')[-1]) for r in swing if r['sweep_scope']==scope and
                    {r['a'],r['b']}=={a,b} and float(r['volume_mm3'] or 0.)>1e-6})
        first[key]=dict(first=ids[0] if ids else None, count=len(ids))
    maxima=dict(active_deg=max(abs(float(r['relative_readback_error_deg'])) for r in active),
                 point_mm=max(float(r['center_or_line_error_mm']) for r in hinges),
                 direction_deg=max(float(r['axis_error_deg']) for r in hinges),
                 ground_mm=max(abs(float(r['difference_mm'])) for r in ground if r['difference_mm']))
    assert maxima['point_mm']<.05 and maxima['ground_mm']<.1
    return dict(delivery=measure,independent_maxima=maxima,source_fingerprints=len(hashes),
                archive_crc=True,readback_rows=dict(joints=len(active),centres=len(hinges),ground=len(ground),
                upper_output=len(output),pair=len(pair),sweep=len(swing)),representative_collision=first,
                hardware=dict(hard=None,zero=None,software=None))


def models():
    full=[(-150.,30.,-50.,50.)]
    return {'original':full,'rear133':[(-133.,30.,-50.,50.)],
            'slot32_depth20':[(-130.,30.,-50.,50.),(-150.,-130.,-50.,-16.),(-150.,-130.,16.,50.)],
            'slot36_depth22':[(-128.,30.,-50.,50.),(-150.,-128.,-50.,-18.),(-150.,-128.,18.,50.)]}


def signed_wheel_distance(points,rectangles,pitch,widths,radii):
    """Distance from pitched plate blocks to horizontal-axis cylinders, in mm."""
    c,s=np.cos(pitch),np.sin(pitch)
    w=points[:,None,:,:]
    x=c[None,:,None]*w[...,0]-s[None,:,None]*w[...,2]
    z=s[None,:,None]*w[...,0]+c[None,:,None]*w[...,2]
    y=w[...,1]
    parts=[]
    for xmin,xmax,ymin,ymax in rectangles:
        d=np.hypot(np.maximum.reduce((xmin-x,x-xmax,np.zeros_like(x))),
                   np.maximum.reduce((-50-z,z+42,np.zeros_like(z))))-radii
        lateral=np.maximum(ymin-(y+widths),(y-widths)-ymax)
        sep=np.hypot(np.maximum(d,0),np.maximum(lateral,0))
        parts.append(np.where((d<=0)&(lateral<=0),np.maximum(d,lateral),sep))
    return np.min(parts,axis=0).min(axis=-1)


def foot_geometry(trajectory, grid=True):
    profiles=models()
    out=[]
    result={}
    for leg in 'LR':
        raw=np.array([[[float(r[f'{leg}_{n}_{a}_mm'])-float(r[f'{leg}_E_{a}_mm']) for a in 'xyz']
                        for n in 'WA'] for r in trajectory])
        pts=np.repeat(raw,[1,2],axis=1)
        pts[:,1,1]-=16
        pts[:,2,1]+=16
        heights=np.array([float(r[f'{leg}_E_z_mm']) for r in trajectory])
        air=np.array(['E' not in r[f'{leg}_mode'] for r in trajectory])
        for name,blocks in profiles.items():
            clearance=signed_wheel_distance(pts,blocks,np.array([0.]),[14.,4.,4.],
                                            [level.DESIGN.radius*1000,level.DESIGN.aux_radius*1000,level.DESIGN.aux_radius*1000])[:,0]
            result[f'{leg}_{name}']=dict(min_mm=clearance.min(),intersection_steps=np.flatnonzero(clearance< -1e-6),
                                        min_after_lift_mm=clearance[air].min())
            for i,dim in enumerate(clearance):
                out.append(dict(step=i,leg=leg,profile=name,airborne=air[i],plate_wheel_clear_signed_mm=dim,
                                lowest_plate_mm=heights[i]-50.))
        if not grid:
            continue
        # Four substeps between samples. Linear world positions define this independent geometric proxy.
        n=4
        t=np.arange((len(pts)-1)*n+1)/n
        coord=np.stack([np.interp(t,np.arange(len(pts)),a) for a in pts.reshape(len(pts),-1).T],axis=-1).reshape(-1,3,3)
        h=np.interp(t,np.arange(len(pts)),heights)
        a0=np.flatnonzero(air)[0]
        orientations=np.deg2rad(np.arange(-60.,60.01,.5))
        clearance=signed_wheel_distance(coord,profiles['original'],orientations,
                                        [14.,4.,4.], [level.DESIGN.radius*1000,level.DESIGN.aux_radius*1000,level.DESIGN.aux_radius*1000])
        pr=orientations[None,:]
        lowest=h[:,None]+np.minimum(150*np.sin(pr),-30*np.sin(pr))-50*np.cos(pr)
        for end_gap in (20.,39.):
            # Allow a continuous rise to required stowed clearance over the release span.
            need=end_gap*np.minimum(1,np.maximum(0,(t-a0)/40.))**2
            allowed=(clearance>=.5)&(lowest>=need[:,None]-1e-7)
            begin=a0*n
            curr=np.zeros(len(orientations),dtype=bool)
            mid=len(curr)//2
            curr[mid]=allowed[begin,mid]
            parent=np.full((len(t),len(curr)),-1,dtype=int)
            last=begin
            for i in range(begin+1,len(t)):
                next_set=np.zeros_like(curr)
                for j in np.flatnonzero(allowed[i]):
                    ids=np.flatnonzero(curr[max(0,j-2):j+3])+max(0,j-2)
                    if len(ids):
                        next_set[j]=True
                        parent[i,j]=ids[np.argmin(abs(ids-j))]
                if not next_set.any():
                    break
                curr=next_set
                last=i
            goal=np.flatnonzero(curr)
            result[f'{leg}_pitch_{int(end_gap)}']=dict(start=float(t[begin]),last_reachable=float(t[last]),
                 complete=last==len(t)-1,grid_deg=.5,maximum_delta_deg_per_original_sample=4.,
                 terminal_static_nearest_deg=np.rad2deg(orientations[np.argmin(np.where(allowed[-1],abs(orientations),100))])
                 if allowed[-1].any() else None)
            if len(goal):
                j=goal[np.argmin(abs(orientations[goal]))]
                for i in range(last,begin-1,-1):
                    out.append(dict(step=t[i],leg=leg,profile=f'original_pitch_{int(end_gap)}',airborne=True,
                        plate_wheel_clear_signed_mm=clearance[i,j],lowest_plate_mm=lowest[i,j],pitch_deg=np.rad2deg(orientations[j])))
                    j=parent[i,j]
    table('脚掌收纳逐帧几何.csv' if grid else '脚掌收纳554样点复核.csv',out)
    return result


def contact_region():
    rows=[]
    for shape,rects in models().items():
        area=sum((x1-x0)*(y1-y0) for x0,x1,y0,y1 in rects)
        hull=ConvexHull([(x,y) for a,b,c,e in rects for x in (a,b) for y in (c,e)])
        # Real material cells beget their own pressure bound. The erosion is a conservative, separate pressure proxy.
        grid=[]
        for a,b,c,e in rects:
            xx=np.linspace(a,b,int(np.ceil((b-a)/5))+1)
            yy=np.linspace(c,e,int(np.ceil((e-c)/5))+1)
            grid.extend(((x0+x1)/2000,(y0+y1)/2000,(x1-x0)*(y1-y0)*1e-6)
                        for x0,x1 in zip(xx,xx[1:]) for y0,y1 in zip(yy,yy[1:]))
        grid=np.array(grid)
        n=len(grid)
        x,y,A=grid.T
        U=coo_matrix((np.tile(np.column_stack((np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4),
                                          -MU*np.cos(np.pi/8)*np.ones(8))).ravel(),n),
                    (np.repeat(np.arange(8*n),3),np.repeat(3*np.arange(n),24)+np.tile(np.arange(3),8*n))),
                    shape=(8*n,3*n)).tocsr()
        E=np.zeros((5,3*n))
        E[0,2::3]=1; E[1,2::3]=x; E[2,2::3]=y
        E[3,0::3]=1; E[4,1::3]=1
        yaw=np.zeros(3*n)
        yaw[0::3]=-y
        yaw[1::3]=x
        for N,cp,pressure in [(100.,c,p) for c in (-60.,-140.) for p in (20.,40.,100.)]:
            lim=[v for a in A for v in ((None,None),(None,None),(0.,1000*pressure*a))]
            opt=linprog(-yaw,A_eq=E,b_eq=[N,N*cp/1000,0,0,0],A_ub=U,b_ub=np.zeros(8*n),bounds=lim,method='highs')
            ext=[]
            for lever in (E[1],E[2]):
                for s in (1.,-1.):
                    v=linprog(s*lever,A_eq=E[[0]],b_eq=[N],A_ub=U,b_ub=np.zeros(8*n),bounds=lim,method='highs')
                    ext.append(1000*v.fun/(s*N) if v.success else None)
            rows.append(dict(geometry=shape,area_mm2=area,geometric_hull_mm2=hull.volume,
                  cop_if_unbounded_x_min_mm=hull.points[:,0].min(),cop_if_unbounded_x_max_mm=hull.points[:,0].max(),
                  cop_if_unbounded_y_abs_mm=50.,mean_pressure_if_100N_kPa=100./area*1000,
                  comparison_normal_N=N,CoP_x_mm=cp,per_cell_pressure_cap_kPa=pressure,
                  bounded_CoP_x_min_mm=ext[0],bounded_CoP_x_max_mm=ext[1],
                  bounded_CoP_y_min_mm=ext[2],bounded_CoP_y_max_mm=ext[3],
                  zero_tangential_yaw_status=opt.status,yaw_capacity_Nm=-opt.fun if opt.success else None,
                  generic_pure_translation_capacity_N=MU*N*np.cos(np.pi/8)))
    table('真实足底区域与摩擦扳手.csv',rows)
    return rows


def segments(dataset,band_limits=None):
    """Joint LP, adding optional limits on distinct band reactions and caster roll."""
    extra=0 if band_limits is None else 1
    mats=[v[0] for v in dataset]
    offset=np.r_[0,np.cumsum([len(m['bounds']) for m in mats])]
    take_i,take_j,take_v,rhs=[],[],[],[]
    def maps(m,data):
        n=len(m['bounds'])
        out=np.zeros((32,n))
        out[:18]=m['force'].reshape(18,n)
        for side,(bands,moment) in data.items():
            out[30+side]=moment
            for t,i,_ in bands:
                k=18+6*side+3*int(t>0.)
                out[k:k+3,i:i+3]=np.eye(3)
        return out
    prev=maps(*dataset[0][:2])
    for i,(m,data,*_) in enumerate(dataset[1:],1):
        now=maps(m,data)
        for k,(a,b) in enumerate(zip(prev,now)):
            if k>=18 and not extra:
                continue
            if not (a.any() or b.any()):
                continue
            cap=2.5 if k<30 else band_limits
            for x in (-1.,1.):
                for v,o,sgn in ((a,offset[i-1],x),(b,offset[i],-x)):
                    nz=np.flatnonzero(v)
                    take_i.extend([len(rhs)]*len(nz)); take_j.extend(nz+o); take_v.extend(sgn*v[nz])
                rhs.append(cap)
        prev=now
    A=coo_matrix((take_v,(take_i,take_j)),shape=(len(rhs),offset[-1])).tocsr()
    c=np.zeros(offset[-1])
    c[offset[1:]-1]=1.
    fit=linprog(c,A_eq=block_diag([m['eq'] for m in mats],format='csr'),b_eq=np.concatenate([m['b'] for m in mats]),
                A_ub=vstack((block_diag([m['ub'] for m in mats],format='csr'),A),format='csr'),
                b_ub=np.r_[np.concatenate([m['u'] for m in mats]),rhs],
                bounds=[b for m in mats for b in m['bounds']],method='highs')
    if not fit.success:
        return dict(status=fit.status, reason=fit.message),[]
    rows=[]
    values=[]
    for i,(m,data,tag) in enumerate(dataset):
        z=fit.x[offset[i]:offset[i+1]]
        v=maps(m,data)@z
        values.append(v)
        row=dict(step=i,stage=tag,peak_motor_Nm=max(abs(m['m_motor']@z+m['g_motor'])),
                 max_balance_abs=max(abs(m['eq']@z-m['b'])))
        row.update({f'{leg}{part}_{a}_N':v[9*j+3*k+c] for j,leg in enumerate('LR') for k,part in enumerate('EWA') for c,a in enumerate('xyz')})
        row.update({f'{leg}_{sign}_{a}_N':v[18+6*j+3*k+c] for j,leg in enumerate('LR') for k,sign in enumerate(('minus','plus')) for c,a in enumerate('xyz')})
        row.update({f'{leg}_roll_Nm':v[30+j] for j,leg in enumerate('LR')})
        rows.append(row)
    delta=abs(np.diff(values,axis=0))
    return dict(status=0,samples=len(rows),joint_peak=max(r['peak_motor_Nm'] for r in rows),
                group_delta_N=delta[:,:18].max(),band_normal_delta_N=delta[:,20:30:3].max(),
                band_all_delta_N=delta[:,18:30].max(),roll_delta_Nm=delta[:,30:].max(),
                maximum_balance_abs=max(r['max_balance_abs'] for r in rows)),rows


def source_path(n):
    base,choices,sole,cx,T,landing,laws=e5.path_data()
    seq=list(base)
    for start,stage,end in choices:
        seq.extend(level.branch(start,stage,end,n,T,landing,.039))
    last=seq[-1]
    seq.extend(dict(last,tag='right_aux_ramp',normal={},min_aux=10. if j==16 else 0.,progress=j/16.)
               for j in range(1,17))
    return seq,sole,cx,laws


def split_continuity(seq,sole,cx):
    L=[(t,r,None) for t,r in caster.normal_points(0.)]
    nodes={i:(L,None,0) for i in range(2)}
    result=[]
    for lateral,limit,tag in [(False,None,'group'),(False,.05,'band_and_roll'),(True,.05,'band_roll_lateral')]:
        data=[]
        for r in seq:
            m=level.matrix(r,sole,cx,mu=MU,edge=EDGE)
            q,s,_=caster.add_split(m,r['config'],nodes,traction=lateral)
            data.append((q,s,r['tag']))
        recap,trace=segments(data,limit)
        if trace:
            name=f'分带连续性_{len(seq)}_{tag}.csv'
            table(name,trace)
            recap['file']=name
        result.append(dict(recap,samples=len(seq),case=tag,lateral_sensitivity=lateral,
                           band_component_cap_N=2.5 if limit is not None else None,axial_moment_cap_Nm=limit))
    return result


def pitch_window(seq,sole,cx,laws):
    right=laws[1]
    pivot=254
    st=seq[pivot]['config']
    reference,_=foot.reference(st,laws)
    def with_rest(target,source):
        cfg=replace(source,rest=source.rest+(target-(source.stiffness*(reference[1]+source.rest)-foot.FOOT_MASS*foot.m.G*cx))/source.stiffness)
        return laws[0],cfg
    trials={'C2':laws,'C2_preload_4p746':with_rest(4.746,right)}
    for src in ('OC','CE'):
        # Preserve the existing reference structure while changing the right
        # anchor arm and preload. The chart supplies the reaction Jacobian.
        model=replace(right,schedule_source=src)
        mr,_=foot.reference(st,(laws[0],model))
        m=replace(model,rest=model.rest+(4.746-(model.stiffness*(mr[1]+model.rest)-foot.FOOT_MASS*foot.m.G*cx))/model.stiffness)
        trials[f'target_right_{src}']=(laws[0],m)
    profiles={
        'left_CE_gate_5deg':(4.746,-12.18364,5.,-50.,30.),
        'left_CE_gate_7deg':(4.746,-12.18364,7.,-50.,30.),
        'left_CE_gate_5deg_low':(4.65,-12.18364,5.,-50.,30.),
    }
    rows=[]
    intersections={}
    def assemble(r,key,mu,edge):
        if key in trials:
            return level.matrix(r,sole,cx,trials[key],mu=mu,edge=edge)
        target,onset,width,release,travel=profiles[key]
        st=r['config']
        chart,jac=foot.reference(st,foot.Elastic(1.,0.,1.,0.))
        s,ds=foot.smooth_reference(np.clip((chart[0]-np.deg2rad(onset))/np.deg2rad(width),0,1),np.deg2rad(width),2)
        u,du=foot.smooth_reference(np.clip((chart[1]-np.deg2rad(release))/np.deg2rad(travel),0,1),np.deg2rad(travel),2)
        boost=(target-(right.stiffness*(reference[1]+right.rest)-foot.FOOT_MASS*foot.m.G*cx))/right.stiffness
        shift=boost*s*(1-u)
        local=(laws[0],replace(right,rest=right.rest+shift))
        m=level.matrix(r,sole,cx,local,mu=mu,edge=edge)
        if m is None:
            return None
        # Single right torsion spring V=k(psi-ref-rest-shift)^2/2,
        # so its reference raises joint reactions on both connected legs.
        kdelta=-m['spring_foot'][1]
        dq=np.r_[st['decode'][0]@(kdelta*boost*ds*(1-u)*jac[0]),
                 st['decode'][1]@(-kdelta*boost*s*du*jac[1])]
        m['g_motor']+=dq
        m['reference_motor']+=dq
        m['u'][-16:]+=np.r_[dq,-dq]
        return m

    case_names=list(trials)+list(profiles)
    for mu,edge in ((.50,.003),(.45,.005)):
        iv=[]
        for i,r in enumerate(seq):
            source=r['config']
            for key in case_names:
                m=assemble(r,key,mu,edge)
                row=dict(step=i,stage=r['tag'],trial=key,mu=mu,CoP_mm=edge*1000)
                if m is None:
                    rows.append(dict(row,status='geometry'))
                    continue
                res=e5.solve(m)
                row.update(status='pass' if res.success else 'force',peak_Nm=res.fun if res.success else None,
                           right_reference_motor_peak_Nm=max(abs(m['reference_motor'][4:])),
                           left_reference_motor_peak_Nm=max(abs(m['reference_motor'][:4])),
                           left_stop_Nm=m['stop_foot'][0],right_stop_Nm=m['stop_foot'][1],
                           left_foot_gap_mm=m['foot_gap'][0]*1000,right_foot_gap_mm=m['foot_gap'][1]*1000)
                if 'E' in r['mode'][1]:
                    idx=6+int('E' in r['mode'][0])
                    row['right_required_ground_y_Nm']=m['b'][idx]
                    if i in range(233,256):
                        e=np.arange(len(m['b']))!=idx
                        a,b=[e5.solve(m,eq=m['eq'][e],b=m['b'][e],c=m['eq'][idx]*s) for s in (1.,-1.)]
                        if a.success and b.success:
                            row.update(low_right_Nm=a.fun,high_right_Nm=-b.fun)
                            iv.append((key,a.fun,-b.fun))
                rows.append(row)
        for key in case_names:
            q=[(a,b) for label,a,b in iv if label==key]
            intersections[f'{mu}/{edge}/{key}']=dict(count=len(q),lo=max(a for a,b in q) if q else None,hi=min(b for a,b in q) if q else None)
    # Joint-load check of the complete fixed-path models and the locally
    # contiguous 233–255 support segment.
    coupled=[]
    supports=[(t,r,None) for t,r in caster.normal_points(0.)]
    anchors=read_json(CAD/'E5_脚掌轴序与OC_CE安装候选.json')
    for label in case_names:
        tests=[('critical',range(233,256)),('handoff',range(213,len(seq))),('whole',range(len(seq)))]
        for name,indices in tests:
            parts=[assemble(seq[i],label,MU,EDGE) for i in indices]
            status='geometry' if any(v is None for v in parts) else None
            rec={}
            if status is None:
                fit,off=level.joint.couple(parts,2.5,2.5)
                status='pass' if fit.success else 'force'
                if fit.success:
                    tau=[-(m['m_motor']@fit.x[off[i]:off[i+1]]+m['g_motor']) for i,m in enumerate(parts)]
                    rec['maximum_motor_Nm']=max(abs(np.asarray(tau)).ravel())
                if name=='critical':
                    combined=[]
                    for m,i in zip(parts,indices):
                        q,data,_=caster.add_split(m,seq[i]['config'],{k:(supports,None,0) for k in range(2)})
                        combined.append((q,data,seq[i]['tag']))
                    rec['split_band_smoothing'],trace=segments(combined,.05)
                    if trace:
                        for i,row in zip(indices,trace):
                            row['step']=i
                        file=f'Pitch与分带联合_{label}.csv'
                        table(file,trace)
                        rec['split_band_smoothing']['file']=file
            coupled.append(dict(trial=label,segment=name,frames=len(indices),status=status,**rec))
    ankle=[]
    for label in ('C2_preload_4p746','left_CE_gate_7deg'):
        for shape in ('common','offset14'):
            combo=[]
            for i in range(233,256):
                r=seq[i]
                m=assemble(r,label,MU,EDGE)
                geom=anchors[f'{i}.R']
                axis=np.array(geom['roll_axis'])
                E=np.array(geom['E'])
                origin=np.array(geom['common_roll_point' if shape=='common' else 'offset_roll_point'])
                offset=(origin-E)/1000
                angular=np.zeros(len(m['bounds']))
                ankle_cg=np.array([cx,0,-.025])
                goal=-axis@np.cross(ankle_cg-offset,[0.,0.,-foot.FOOT_MASS*foot.m.G])
                for j,(leg,role,xy) in enumerate(m['contact_blocks']):
                    if leg==1 and role==0:
                        pos=np.r_[xy,-r['h']]-r['config']['xyz'][1,3]-offset
                        angular[3*j:3*j+3]=axis@np.cross(pos,np.eye(3)).T
                # The real Roll axis (common or offset) carries no spring
                # moment at the neutral zero-Roll configuration.
                m['eq']=np.vstack((m['eq'],angular))
                m['b']=np.r_[m['b'],goal]
                q,data,_=caster.add_split(m,r['config'],{k:(supports,None,0) for k in range(2)})
                combo.append((q,data,r['tag']))
            res,series=segments(combo,.05)
            ankle.append(dict(trial=label,topology=shape,axis='right_stance_native_roll_at_zero',
                              swing_roll='not certified',result=res))
            if series:
                for i,row in enumerate(series,233):
                    row['step']=i
                name=f'Pitch与真实Roll轴_{label}_{shape}.csv'
                table(name,series)
                res['file']=name
    table('Pitch传力和区间逐帧.csv',rows)
    return dict(intervals=intersections,joint_runs=coupled,cross_local_CE_gates=profiles,ankle_roll_critical=ankle,
                laws={k:[asdict(v) for v in s] for k,s in trials.items()},
                right_leg_max_q_span_deg=np.rad2deg(np.ptp([r['config']['q'][1,:,0] for r in seq[213:256]],axis=0)),
                right_ce_span_deg=np.rad2deg(np.ptp([r['config']['angle'][1] for r in seq[213:256]])),
                reference_arm_mm=26.08,pitch_4p746_force_lower_N=4.746/.02608)


def foot_load_replay(seq,sole,cx):
    outcome=[]
    for label,shape in models().items():
        rear=.133 if label=='rear133' else .150
        foot_range=(rear,.030)
        # The retained four original CoP corner sites are strictly inside the
        # slot's two rear rails. Holding the archived mass isolates geometry.
        for x in (-rear+EDGE,.030-EDGE):
            for y in (-.050+EDGE,.050-EDGE):
                assert any(a<=1000*x<=b and c<=1000*y<=e for a,b,c,e in shape)
        parts=[level.matrix(r,foot_range,cx,mu=MU,edge=EDGE) for r in seq]
        sol,ids=level.joint.couple(parts,2.5,2.5)
        if sol.success:
            replay=level.joint.summarize(parts,sol.x,ids,seq,MU,foot_range,.100)
            peak=max(abs(r[f'M{i}_Nm']) for r in replay for i in range(1,9))
            outcome.append(dict(shape=label,point_fail_count=0,joined=True,peak_Nm=peak))
        else:
            failures=[i for i,m in enumerate(parts) if not e5.solve(m).success]
            outcome.append(dict(shape=label,point_fail_count=len(failures),first_failures=failures[:20],joined=False))
    return outcome


def main():
    TARGET.mkdir(exist_ok=True)
    audit=native_audit()
    path=read_table(e5.HORIZONTAL)
    geom=foot_geometry(path)
    dense_geom=foot_geometry(read_table(OUT/'E2_加密复核_81_mu0.50_CoP3mm.csv'),grid=False)
    surface=contact_region()
    s,sole,cx,laws=source_path(41)
    pitch=pitch_window(s,sole,cx,laws)
    shape=foot_load_replay(s,sole,cx)
    split=split_continuity(s,sole,cx)
    dense,_,_,_=source_path(81)
    split+=split_continuity(dense,sole,cx)
    dump('最终数学回读汇总.json',dict(native=audit,foot_geometry=geom,dense_foot_geometry=dense_geom,
                                     contact_region=surface,foot_load_replay=shape,
                                     passive_pitch=pitch, split_continuity=split))


if __name__=='__main__':
    main()
