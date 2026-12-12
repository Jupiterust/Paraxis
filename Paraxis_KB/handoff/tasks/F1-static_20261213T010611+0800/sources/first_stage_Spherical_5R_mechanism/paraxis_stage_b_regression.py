"""Fixed-path baseline replays and finite-width contact/wrench differences."""

import numpy as np
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation

import paraxis_round4_joint as joint
import paraxis_round4_reference as common
import paraxis_round5_loads as old
import paraxis_round5_reference as profiles
import paraxis_stage_b_geometry as geom
import paraxis_staged_foot as foot
import verify_paraxis_staged as past
from paraxis_stage_b_interface import OUT, read, table, write


def compare_wheels(case, points, n, H):
    thin=geom.tyre(points[:,4],n,geom.BASE.radius)
    thick=geom.tyre(points[:,4],n,geom.BASE.radius,.028)
    aux=geom.tyre(points[:,5],n,geom.BASE.aux_radius,.022)
    rows=[]
    for i,leg in enumerate('LR'):
        d=thick[i]-thin[i]
        origin=points[i,4]
        test=np.array([20.,0.,100.])
        moment1=np.cross(thin[i]-origin,test)
        moment2=np.cross(thick[i]-origin,test)
        delta=moment2-moment1
        # Verify support function and wrench translation independently.
        nz=n[i,2]
        bottom_z=origin[2]-geom.BASE.radius*np.sqrt(1-nz*nz)-.014*abs(nz)
        assert abs(thick[i,2]-bottom_z)<1.e-10 and abs(np.dot(thick[i]-origin,n[i]))<=.014+1.e-11
        assert np.max(abs(delta-np.cross(d,test)))<1.e-10
        rows.append(dict(case=case,leg=leg,camber_deg=np.rad2deg(np.arcsin(nz)),thin_z_mm=1000*(thin[i,2]+H),
                        finite_z_mm=1000*(thick[i,2]+H),aux_finite_z_mm=1000*(aux[i,2]+H),
                        delta_x_mm=d[0]*1000,delta_y_mm=d[1]*1000,delta_z_mm=d[2]*1000,
                        finite_contact_axial_mm=1000*(thick[i]-origin)@n[i],
                        delta_Mx_Nm=delta[0],delta_My_Nm=delta[1],delta_Mz_Nm=delta[2],
                        test_force_X_N=test[0],test_force_Y_N=test[1],test_force_Z_N=test[2]))
    return rows


def trajectory_pose(q,pi,px):
    angle=np.array([[[float(px[f'q_{leg}{g+1}']),float(px[f'theta_{leg}{g+1}_deg'])] for g in range(2)] for leg in 'LR'])
    return foot.prepare(q,np.deg2rad(angle),pi)


def line_394(records,sole,cx,name):
    pair=common.installed_pair(records[-1]['law'],1.)
    if name=='C2_quintic_width_1.25':
        gate=(next(r for r in records if r['tag']=='lift_L'),next(r for r in records if r['tag']=='roll'))
        pair=tuple(profiles.tune(e,1.25,g,k) for k,(e,g) in enumerate(zip(pair,gate)))
    by_stage={}
    for r in records:
        by_stage.setdefault(r['tag'],[]).append(r)
    loaded=[]
    from paraxis_audit_cad import read as rows
    raw=rows(old.OUT/f'394mm_{name}_联合逐帧.csv')
    for d in raw:
        band=by_stage[d['stage']]
        u=float(d['progress'])
        mid=min(band,key=lambda a:abs(a['progress']-u))
        a=max((a for a in band if a['progress']<=u+1.e-10),key=lambda r:r['progress'],default=mid)
        b=min((a for a in band if a['progress']>=u-1.e-10),key=lambda r:r['progress'],default=mid)
        k=(u-a['progress'])/(b['progress']-a['progress']) if b['progress']>a['progress'] else 0.
        ns={h:a['normal'][h]+k*(b['normal'][h]-a['normal'][h]) for h in a['normal'].keys()&b['normal'].keys()}
        st=trajectory_pose(geom.BASE,np.deg2rad(float(d['pitch_deg'])),d)
        loaded.append(dict(mid,h=float(d['height_mm'])/1000,normal=ns,progress=u,config=st,
             mode=(d['L_mode'],d['R_mode']),z=a['z']+k*(b['z']-a['z']),law=common.law_for_row('mirror',mid,pair)))
    return loaded


def wheel_replace(st):
    r=dict(st)
    p=st['xyz']
    n=st['n']
    r['w']=geom.tyre(p[:,4],n,geom.BASE.radius,.028)
    r['a']=geom.tyre(p[:,5],n,geom.BASE.aux_radius,.022)
    return r


def planar_replay(label,records,sole,cx,mu,edge):
    changed=[dict(r,config=wheel_replace(r['config'])) for r in records]
    assert max(abs(r['config']['n'][:,2]).max() for r in records)<1.e-10
    # At zero camber both selected centerline patches are identical and are
    # allowed contact points of the cylinder. The same planar Jacobian applies.
    outer,sol=joint.solve(changed,sole,cx,mu=mu,edge=edge)
    if sol:
        original=sol[-1]
        outer['last_clearance_mm']=[original[j+'_clearance_mm'] for j in 'LR']
        outer['last_main_aux_normal_N']=[original[f'{a}{b}_Fz_N'] for a in 'LR' for b in 'WA']
        for key in ('height_mm','pitch_deg'):
            outer[f'last_{key}']=original[key]
        table(f'B4_{label}_有限宽平面逐帧.csv',sol)
    return outer


def main():
    src=read(OUT/'B1_Paraxis姿态接口_v2.json')
    variants=[]
    for s in src['poses']:
        p=np.array([[*a['points_world_mm'].values()] for a in s['legs']])/1000
        n=np.array([a['leg_plane_normal_world'] for a in s['legs']])
        variants.extend(compare_wheels(s['pose_id'],p,n,0.))
    patterns=[]
    for theta in (-20.,-10.,-5.,0.,5.,10.,20.):
        n=Rotation.from_euler('x',theta,degrees=True).apply([0.,1.,0.])
        p=np.zeros((2,6,3))
        p[:,4,2]=geom.BASE.radius
        p[:,5,2]=geom.BASE.aux_radius
        patterns.extend(compare_wheels(f'camber_{theta:g}_deg',p,np.broadcast_to(n,(2,3)),0.))
    table('B3_薄轮与有限宽接点及力臂.csv',variants+patterns)
    rows, sole,cx=joint.records()
    out={'397mm_original':planar_replay('397原始',rows,sole,cx,.50,.003)}
    for label in ('C1_cubic','C2_quintic_width_1.25'):
        out['394mm_'+label]=planar_replay('394_'+label,line_394(rows,sole,cx,label),sole,cx,.45,.005)
    # The horizontal approach and its 101-frame extension share the same
    # ideal body-level reference, not the installed C2 spring law.
    from paraxis_audit_cad import read as csv_read
    _,sole450,cx450=old.paths.config(450)
    ideal=foot.Elastic(1.,0.,0.,0.,body=1.)
    first=past.read('机身水平参考_重新优化.csv')
    second=csv_read(old.lateral.OUT/'P2_水平机身_首轮承载至左脚卸载.csv')
    sections={}
    for label,source in [('站立首触到29N',first),('首轮到左足零载',second)]:
        modified=[]
        for i,r in enumerate(source):
            q,h,pi=past.config(r)
            st=wheel_replace(foot.prepare(geom.BASE,q,pi))
            norm={}
            if label=='站立首触到29N' or i==0:
                norm[(0,1)]=float(r['L_wheel_N'])
            if label!='站立首触到29N' and i==len(source)-1:
                norm[(0,0)]=0.
            updated=dict(config=st,law=ideal,body_sole=True,mode=(r['mode_L'],r['mode_R']),
                         z=0.,air='body',h=h,normal=norm,tag='450_level',progress=i/(len(source)-1))
            modified.append(updated)
        sections[label]=modified
        out['450_'+label]=planar_replay('450_'+label,modified,sole450,cx450,mu=.50,edge=.003)
    approach=sections['站立首触到29N']
    hold=approach[-1]
    bridge=[dict(hold,normal={(0,1):v},tag='450_stationary_ramp',progress=v/29.43)
            for v in np.linspace(0.,29.43,13)[1:-1]]
    joined=approach[:-1]+bridge+approach[-1:]+sections['首轮到左足零载']
    out['450_插入定姿加载后联合']=planar_replay('450_插入定姿加载后联合',joined,sole450,cx450,.50,.003)
    write('B4_固定路径回归.json',dict(planar=out,selected_cylinder_patch='minimum height, midpoint when zero camber',
        finite_patch_pressure_distribution_solved=False,
        wrench_example='same hub-centered F=[20,0,100] N, compare signed moment shift only',
        finite_width_main_max_drop_in_seven_mm=max(-x['delta_z_mm'] for x in variants)))
    print(out,flush=True)


if __name__=='__main__':
    main()
