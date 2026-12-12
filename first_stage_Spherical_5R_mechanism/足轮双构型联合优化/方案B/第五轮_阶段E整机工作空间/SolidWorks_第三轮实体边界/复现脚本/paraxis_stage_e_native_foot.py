"""Native local foot/reference placements following the level-branch frames."""

import numpy as np

from paraxis_stage_e_native import (HANDOFF, OUT, SOURCE, STAGE, WORK, X, Y, Z, axis,
                                   R_AUX, R_MAIN, horizontal, read_csv, transform, tsv, turn, unit, write)


def pair(a,b):
    return ('measure',a,b)


def wheel_and_ground_interval(E,W,A):
    # Wheel with Y axle against a Y-extruded shoe. This is an exact planar
    # solid-envelope test because the Y spans overlap, before considering
    # the remaining bodies or the ankle joint axes.
    angle=np.linspace(-90.,90.,1801)
    rad=np.deg2rad(angle)
    co,si=np.cos(rad),np.sin(rad)
    def radial_gap(center,radius):
        x,y,z=center-E
        local_x=co*x-si*z
        local_z=si*x+co*z
        dx=np.maximum(0.,np.maximum(-150.-local_x,local_x-30.))
        dz=np.maximum(0.,np.maximum(-50.-local_z,local_z+42.))
        return np.hypot(dx,dz)-radius
    v1=radial_gap(W,R_MAIN)
    v2=radial_gap(A,R_AUX)
    zmin=E[2]+np.min(np.stack([-si*x+co*z for x in (-150,30) for z in (-50,-42)]),axis=0)
    level=len(angle)//2
    result=dict(level_main_wheel_signed_gap_mm=float(v1[level]),level_aux_wheel_signed_gap_mm=float(v2[level]),
                sign_convention='negative is sole plate intrusion into cylinder envelope')
    def maximum_rear(center,radius):
        x,_,z=center-E
        dz=max(0.,-50.-z,z+42.)
        if x>=30. or dz>=radius+.5:
            return None
        return max(0.,float(-x-np.sqrt((radius+.5)**2-dz**2)))
    result['horizontal_max_rear_mm_for_main_wheel_0p5']=maximum_rear(W,R_MAIN)
    result['horizontal_max_rear_mm_for_aux_wheel_0p5']=maximum_rear(A,R_AUX)
    for clear in (0.,20.,39.):
        viable=(np.minimum(v1,v2)>=.50-1e-10)&(zmin>=clear-1e-10)
        ii=np.flatnonzero(viable)
        groups=np.split(ii,np.where(np.diff(ii)>1)[0]+1) if len(ii) else []
        key=str(int(clear))
        result['pitch_intervals_deg_for_ground_'+key]=[[float(angle[g[0]]),float(angle[g[-1]])] for g in groups]
        result['nearest_level_pitch_deg_for_ground_'+key]=None if not len(ii) else float(angle[ii[np.argmin(abs(angle[ii]))]])
    return result


def make():
    frames=[horizontal(row) for row in read_csv(STAGE/SOURCE)]
    diag={int(a['step']):a for a in read_csv(HANDOFF/'C2水平复放_约束逐帧诊断.csv')}
    q={}
    for frame in frames:
        step=frame['step']
        if step not in range(213,256) and step not in (264,295,377,393):
            continue
        for i, leg in enumerate('LR'):
            O=np.asarray(frame['O'][i])
            C,D,P,E,W,A=np.asarray(frame['pts'][i])
            n=unit(np.asarray(frame['n'][i]))
            pCE=unit(E-C)
            pOC=unit(C-O)
            R_ce=np.column_stack((pCE,-n,np.cross(pCE,-n)))
            R_sole=turn(frame['foot_world'][i],Y)
            hinge_pitch=float(np.rad2deg(np.arctan2((R_ce.T@R_sole)[0,2],(R_ce.T@R_sole)[0,0])))
            outboard=(-1. if i==0 else 1.)*Y
            C_oc=C-33.*pOC+34.*outboard
            C_ce=C+26.*pCE+34.*outboard
            E_ce=E-32.*pCE+34.*outboard
            E_ref=E+np.asarray([-22.,0.,14.])+34.*outboard
            target='support' if 'E' in frame['mode'][i] else 'stow'
            effort=np.linalg.norm(np.cross(E_ref-E,R_sole[:,1]))
            q[f'{step}.{leg}']=dict(step=step,leg=leg,operation=target,O=O.tolist(),C=C.tolist(),E=E.tolist(),
                  common_roll_point=E.tolist(),offset_roll_point=(E+14.*R_ce[:,2]).tolist(),
                  pitch_point=E.tolist(),pitch_axis=R_sole[:,1].tolist(),roll_axis=R_ce[:,0].tolist(),
                  pitch_demand_deg=hinge_pitch,roll_demand_deg=0.,sole_pitch_world_deg=frame['foot_world'][i],
                  ideal_moment_E_world_Nm=frame['holding_Nm'][i],
                  C2_same_geometry=diag.get(step),reference_attachment_oc_mm=C_oc.tolist(),
                  reference_attachment_ce_c_mm=C_ce.tolist(),reference_attachment_ce_e_mm=E_ce.tolist(),
                  candidate_pitch_input_location_mm=E_ref.tolist(),
                  pitch_rocker_orthogonal_radius_mm=float(effort),
                  minimum_tangential_force_for_ideal_pitch_load_N=float(abs(frame['holding_Nm'][i][1])/(effort/1000.)),
                  OC_to_CE_transfer_endpoints_span_mm=float(np.linalg.norm(C_oc-E_ce)),
                  CE_rod_to_rocker_span_mm=float(np.linalg.norm(E_ce-E_ref)),
                  local_sole_rotation_screen=wheel_and_ground_interval(E,W,A),
                  linkage_status='clearance-only articulated transmission routing; nut anchor, cam, return and force path unqualified')
            if step not in (213,233,244,254,393):
                continue
            for concept in ('common','offset'):
                if concept=='offset' and step not in (213,254,393):
                    continue
                items=[]
                def at(role,name,R,p):
                    items.append(('add',role,name,*transform(R,p)))
                at('CPE','E5_C3_CPE_main_fork',np.column_stack((n,np.cross(pCE,n),pCE)),C)
                at('main_tire','E5_R5_Main_wheel',axis(W,n)[0][:,[2,0,1]],W-14.*n)
                at('aux_tire','E5_C3_AuxFit_Rotor',*axis(A,n))
                at('OC','E5_R5_OC_shaft',*axis(O+91.56243344055494*pOC,pOC))
                at('reference_OC_station','E5_P_reference_station',*axis(C_oc-3.*outboard,outboard))
                at('reference_CE_station','E5_P_reference_station',*axis(E_ce-3.*outboard,outboard))
                at('reference_foot_station','E5_P_reference_station',*axis(E_ref-3.*outboard,outboard))
                for name,station,center in (('OC',C_oc,C-33.*pOC),('CE',E_ce,E-32.*pCE),
                                            ('Foot',E_ref,E+np.asarray([-22.,0.,14.]))):
                    at('reference_'+name+'_lever','E5_P_reference_lever',*axis(center,outboard))
                if concept=='common':
                    at('roll_yoke','E5_C3_Cardan_roll_yoke',R_ce,E)
                    at('cross','E5_C3_Cardan_cross',R_ce,E)
                    at('pitch_yoke','E5_C3_Cardan_pitch_yoke',R_sole,E)
                    at('sole','E5_P_sole_rear150_front30_with_post',R_sole,E)
                    at('axis_roll','E5_P_axis_probe',*axis(E-18.*R_ce[:,0],R_ce[:,0]))
                    at('axis_pitch','E5_P_axis_probe',*axis(E-18.*R_sole[:,1],R_sole[:,1]))
                    items.extend([pair('roll_yoke','pitch_yoke'),pair('pitch_yoke','sole')])
                else:
                    at('roll_yoke','E5_C3_legacy_R5_B_roll_anchor',R_ce,E)
                    at('cross','E5_C3_legacy_R5_B_roll_pitch_gimbal',R_ce,E)
                    at('pitch_pin','E5_C3_legacy_R5_pitch_pin',R_sole,E)
                    at('roll_pin','E5_C3_legacy_R5_roll_pin',R_ce,E)
                    at('sole','E5_P_sole_rear150_front30_with_post',R_sole,E)
                    r=E+14.*R_ce[:,2]
                    at('axis_roll','E5_P_axis_probe',*axis(r-18.*R_ce[:,0],R_ce[:,0]))
                    at('axis_pitch','E5_P_axis_probe',*axis(E-18.*R_sole[:,1],R_sole[:,1]))
                    items.append(pair('roll_yoke','sole'))
                items.extend(pair(a,b) for a,b in (('sole','CPE'),('sole','main_tire'),('sole','aux_tire'),
                         ('roll_yoke','main_tire'),('cross','sole'),('roll_yoke','CPE')))
                for part in ('reference_OC_station','reference_CE_station','reference_foot_station','reference_OC_lever',
                             'reference_CE_lever','reference_Foot_lever'):
                    for other in ('sole','main_tire','aux_tire','CPE','OC','roll_yoke','cross'):
                        items.append(pair(part,other))
                tag=f'E5_F_{step:03d}_{leg}_{concept}'
                tsv(WORK/(tag+'.tsv'),items)
    write(OUT/'E5_脚掌轴序与OC_CE安装候选.json',q)
    stock_path=WORK/'Stock.tsv'
    stock=[('part','E5_P_sole_rear150_front30_with_post'),
           ('+','box',-60,0,-50,*X,*Y,*Z,180,100,8),('+','cyl',0,0,-43,*Z,6,30),
           ('part','E5_P_axis_probe'),('+','cyl',0,0,0,*Z,.65,36),
           ('part','E5_P_reference_station'),('+','cyl',0,0,0,*Z,5,6),
           ('part','E5_P_reference_lever'),('+','cyl',0,0,0,*Z,3,34)]
    if 'E5_P_axis_probe' not in stock_path.read_text('utf-8'):
        with stock_path.open('a',encoding='utf-8',newline='') as f:
            import csv
            csv.writer(f,delimiter='\t',lineterminator='\n').writerows(stock)
    local_axes_sweep()


def local_axes_sweep():
    """Sample the neutral fork geometry, apart from fixed mounting interfaces."""
    rows=[('pair','up','down'),('pair','up','cross'),('pair','cross','down')]
    for kind in ('common','offset'):
        for roll in (-18.,0.,18.):
            for pitch in sorted({-51.26565,*np.arange(-60.,16.,2.)}):
                P=turn(roll,X)
                D=P@turn(pitch,Y)
                shift=(np.array([0.,0.,14.])-P@[0.,0.,14.]) if kind=='offset' else np.zeros(3)
                if kind=='common':
                    keys=('Cardan_roll_yoke','Cardan_cross','Cardan_pitch_yoke')
                else:
                    keys=('legacy_R5_B_roll_anchor','legacy_R5_B_roll_pitch_gimbal','legacy_R5_A_B_ankle_sole')
                tag=f'E5_J_{kind}_{roll:+05.1f}_{pitch:+09.5f}'
                for role,member,R,t in zip(('up','cross','down'),keys,(np.eye(3),P,D),
                                           (np.zeros(3),shift,shift)):
                    rows.append(('body',tag,role,'E5_C3_'+member,*transform(R,t)))
    tsv(WORK/'FootSweep.tsv',rows)


if __name__=='__main__':
    make()
