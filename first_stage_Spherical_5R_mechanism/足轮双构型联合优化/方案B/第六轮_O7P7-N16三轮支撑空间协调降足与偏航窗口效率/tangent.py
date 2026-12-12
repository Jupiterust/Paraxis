"""Independent 24-column physical constraint assembly and archive derivative."""
from a_check import *

def fixed_wrenches(r,q):
    ip=OLD/'CD_同点力学矩阵.npz'
    ib=r.b(ip,'原轮力学矩阵和12轴映射')
    p=r.j(OLD/'C_轮带力变量索引.json','原轮带物理索引')
    for i,row in enumerate(p):
        wheel=next(v for v in q['end_wheels'] if v['wheel']==row['wheel'])
        assert any(mx(a(z)-row['world_point'])<1e-14 for z in wheel['contact_xyz_m']),i
    table=list(csv.DictReader(r.t(OLD/'CD_十二轴角度与力矩.csv','原有符号轴矩对照').splitlines()))
    results={}
    with np.load(io.BytesIO(ib)) as mat:
        for pack,tag in [('C','唯一端点主配载'),('D','独立配载')]:
            rec=r.j(OLD/f'{pack}_{tag}.json','原接触正载和足底零载见证')
            assert rec['pass_'] and rec['call']['point_key']==q['key']
            assert rec['call']['input_matrix_sha']==sha(ib) and rec['call']['geometry_sha']==sha(r.b(OLD/'B_唯一端点四项改善与滚动.json','主独立配载绑定'))
            with np.load(io.BytesIO(r.b(OLD/rec['call']['raw'],'原冻结配载向量'))) as file:
                x=file['x']
            forces=x[:18].reshape((6,3))
            assert all(row['wheel'] in ('WM-L','WM-R','WA-R') for row in p)
            assert rec['zero_sole_load_shape']==[2,720,3] and rec['WA_L_each_zero']
            eq=mx(mat['A']@x-mat['b'])
            cap=float(np.max(mat['U']@x-mat['u']))
            tor=-(mat['motor']@x[:-1]+mat['gravity'])
            torque=mx(tor-[float(v['tau_Nm']) for v in table if v['pack']==pack])
            assert eq<1e-5 and cap<1e-7 and torque<1e-6
            loads=[float(sum(f[2] for f,row in zip(forces,p) if row['wheel']==n)) for n in ('WM-L','WM-R','WA-R')]
            assert min(loads)>0 and abs(sum(loads)-147.15)<1e-5
            results[pack]=dict(force_rows=forces,three_normals_N=loads,normal_lower_N=rec['three_wheel_lower_N'],
                leg_margin_Nm=min(11.16-abs(tor[:8])),crank_margin_Nm=min(10-abs(tor[8:])),
                equilibrium_residual=eq,inequality_violation=cap,torque_readback_residual_Nm=torque,
                zero_slot_definition='WA-L四个胎带、双足各720格不在活动变量，按物理键补零')
    return p,results

def geometry(t,k,q):
    b,R,points,head,lg=t
    vB,om=EYE[:3],EYE[3:6]
    obj=[]
    rows=[]
    def track(key,row,scale,kind):
        rows.append(dict(key=key,row=row,scale=scale,kind=kind))

    for i,p in enumerate(points):
        side='LR'[i]
        O,C,D,P,E,W,A=[p[key] for key in 'OCDPEWA']
        H=vB-skew(O-b)@om
        axis=a(q['end_wheels'][2*i]['axis'])
        inputs=[]
        qs=[]
        gain=[]
        for j,(r0,key) in enumerate(((C-O,'OC'),(D-O,'OD'))):
            body=R.T@r0
            th=np.arctan2(np.linalg.norm(body[[0,2]]),body[1])
            ph=np.arctan2(body[0],-body[2])
            lm=k[key]
            vel=H-skew(r0)@om
            vel[:,6+4*i+2*j]=R@(lm*a([np.sin(th)*np.cos(ph),0,np.sin(th)*np.sin(ph)]))
            vel[:,7+4*i+2*j]=R@(lm*a([np.cos(th)*np.sin(ph),-np.sin(th),-np.cos(th)*np.cos(ph)]))
            inputs.append(vel)
            al,be=np.deg2rad([(60,50),(65,45)][j])
            sign=a([-1,1])
            cosarg=(-np.cos(al)-sign*np.cos(be)*np.cos(th))/(np.sin(be)*np.sin(th))
            g=(sign*np.cos(be)+np.cos(al)*np.cos(th))/(np.sin(be)*np.sin(th)**2*np.sqrt(1-cosarg*cosarg))
            gain.append((g,cosarg,al,be,th))
            qs.append([ph,th])
        VC,VD=inputs
        cp=np.cross(C-O,D-O)
        dn=np.sign(axis@cp)*(np.eye(3)-np.outer(axis,axis))@(-skew(D-O)@(VC-H)+skew(C-O)@(VD-H))/np.linalg.norm(cp)
        J=a([P-C,P-D,axis])
        rhs=a([(P-C)@VC,(P-D)@VD,axis@H-(P-O)@dn])
        VP=np.linalg.solve(J,rhs)
        tx=(E-C)/k['CE']
        dtx=(VP-VC)/k['CP']
        CEY=-axis
        nz=np.cross(tx,CEY)
        dnz=-skew(CEY)@dtx-skew(tx)@dn
        omega=.5*(skew(tx)@dtx-skew(CEY)@dn+skew(nz)@dnz)
        pitch=np.arctan2(-(E-C)[2],(E-C)@yaw(head[i]))
        V=dict(O=H,C=VC,D=VD,P=VP,E=VC+k['CE']*dtx,W=VC+k['w']*k['CE']*dtx,
              A=VC+k['aux'][0]*dtx+k['aux'][1]*(-skew(tx)@dn+skew(axis)@dtx))
        X=yaw(head[i])
        Y=-axis
        angmap=np.column_stack((X,Y,UP))
        idx=14+3*i
        wa=omega-angmap@EYE[idx:idx+3]
        for label,row in zip('XYZ',wa):
            track(side+'/CPE=水平S+Roll+Pitch/'+label,row,1.,'等式')
        # S→Roll→I→Pitch→CPE. The origin shift derivative is
        # −(14 mm eZ) differentiated with the physical I roll.
        S=V['E']-np.outer(.014*Y,EYE[idx])
        obj.append(dict(V=V,S=S,om=omega,Y=Y,X=X,n=axis,lower_j=J,
                        q=qs,upper=gain,pitch=pitch,hip_offset=O-b))
        for qn,point in enumerate(('W','A')):
            iw=2*i+qn
            card=q['end_wheels'][iw]
            ctr=a(card['center'])
            assert mx(ctr-p[point])<1e-13
            for m,xyz in enumerate(card['contact_xyz_m']):
                rel=a(xyz)-ctr
                M=V[point]-skew(rel)@omega+np.outer(np.cross(axis,rel),EYE[20+iw])
                tag=f"{card['wheel']}/{m}"
                if iw in KEEP:
                    for label,row in zip(('法向','纵向','横向'),[M[2],(-X)@M,axis@M]):
                        track(tag+'/'+label,row,.1,'等式')
                else:
                    track(tag+'/正隙率',M[2],.1,'严格内点')
            if qn==0:
                rim=[]
                for sign in (-1,1):
                    arm=-card['radius']*UP+.014*sign*axis
                    G=(V['W']-skew(arm)@omega+np.outer(np.cross(axis,arm),EYE[20+iw]))[2]
                    rim.append(G)
                    track(card['wheel']+f'/rim_{sign}',G,.1,'活动单边')
                track(card['wheel']+'/双缘相容钉住横倾',(rim[0]-rim[1])/.028,1.,'等式')
    G=a([r['row'] for r in rows if r['kind']=='等式'])
    scales=a([r['scale'] for r in rows if r['kind']=='等式'])
    return obj,rows,G,scales

def old_series(r,t,k,q,x,plan):
    src=OLD/'family.py'
    text=r.t(src,'原λ运动解析族，仅取已归档λ=.1的值与导数')
    assert text.count('from audit import *')==1
    scope=dict(np=np,ar=a,mx=mx)
    exec(compile(text.replace('from audit import *',''),str(src),'exec'),scope)
    C=scope['fixed_input'](x,k,plan,mp.mpf)
    S=scope['Series']
    stop=mp.mpf('.1')
    coeff=mp.matrix([mp.mpf(c) for c in q['proof']['chi_series_rad']])
    chi=mp.polyval(list(coeff)[::-1],stop)
    assert abs(float(chi)-t[3][0])<1e-14
    chip=scope['f'](stop,chi,C)[0]
    series=S([stop,1])
    data=[]
    worst=0.
    for i,P in enumerate(t[2]):
        out=scope['point'](series,S([chi,chip]) if i==0 else S([0,0]),i,C)
        ans={}
        for key in 'OCDPEWA':
            raw=out[key]
            orig=a([float(z.c[0]) if isinstance(z,S) else float(z) for z in raw])
            ans[key]=a([float(z.c[1]) if isinstance(z,S) else 0. for z in raw])
            worst=max(worst,mx(orig-P[key]))
        data.append(ans)
    # Coefficient-based old phase derivative, including actual local CPE Pitch.
    coeff2=q['proof']['O_L_heading_integral_series_m']
    dpath_polynomial=mp.polyval([i*mp.mpf(coeff2[i]) for i in range(len(coeff2)-1,0,-1)],stop)
    dpath=scope['f'](stop,chi,C)[1]
    assert abs(dpath-dpath_polynomial)<mp.mpf('2e-13')
    u0=a(plan['fixed_full_input'][:6])
    v0,oracle=explicit(t,k,q,u0)
    translated=a([d['O'][0] for d in data])
    diff=max(mx(data[i][key]-oracle[i][key]) for i in (0,1) for key in 'OCDPEWA')
    main=q['end_wheels'][0]['radius']
    Wrel0=scope['core'](series,S([chi,chip]),0,C)[-1].c[1]
    phased=-(float(dpath)+float(Wrel0))/main+v0[15]
    assert abs(v0[20]-phased)<1e-11 and diff<1e-11 and worst<1e-12
    assert abs(v0[16]-float(chip))<1e-13
    prevphase={n:None if x['phase'][n] is None else float(x['phase'][n]) for n in q['nominal_phases']}
    for vo in q['contacts']:
        j=vo['key']
        if j!='WA-L':
            assert abs(q['nominal_phases'][j]-prevphase[j]-vo['shaft_angle_delta_rad'])<1e-13
    return dict(max_point_readback_m=worst,max_oracle_vs_old_world_rate_m=diff,
                fixed_old_lambda=.1,chi_rate_rad_per_old_lambda=float(chip),O_L_heading_integral_derivative_m=float(dpath),
                old_body_world_Y_m=t[0][1],old_body_world_Y_rate_m_per_lambda=v0[1],old_3_phase_rate_rad=v0[[20,22,23]],
                old_point_rates=data,old_physical_24=v0,previous_phase_rad=prevphase,
                old_WM_L_phase_independent_rate_rad=phased,hip_X_rates_m=translated)

def recovery(G,scales,phys,rows,obj,t,q,k):

    # A seventh row specifies the left CE projection angle rate.
    L=t[2][0]
    dc=L['E']-L['C']
    DV=obj[0]['V']['E']-obj[0]['V']['C']
    gam=(-dc[0]*DV[2]+dc[2]*DV[0])/(dc[0]**2+dc[2]**2)
    U=a([1000*EYE[0],1000*EYE[2],gam,EYE[3],EYE[4],EYE[5],EYE[21]])
    Gs=G*COL/scales[:,None]
    S=np.linalg.svd(Gs,compute_uv=False)

    F=np.vstack((Gs,U*COL))
    # Prescribed mm rates use a characteristic scale of 100 mm.
    Fs=np.diag(np.r_[np.ones(len(G)),.01,.01,np.ones(5)])@F
    Sv=np.linalg.svd(Fs,compute_uv=False)
    basis=[]
    for j in range(7):
        rhs=np.r_[np.zeros(len(G)),np.eye(7)[j]]
        rhs[-7:-5]*=.01
        solved=np.linalg.lstsq(Fs,rhs,rcond=None)[0]*COL
        basis.append(solved)
    B=a(basis).T
    match=mx(B[:,:6]-phys)
    res=mx(Gs@(B/COL[:,None]))
    assert S[16]>.001 and S[17]<1e-11 and Sv[-1]>.001 and res<1e-11 and match<1e-10
    for row in rows:
        row['matrix_recovered_basis_residual']=mx(row['row']@B) if row['kind']!='严格内点' else None
    arm=(t[2][0]['W']-t[2][0]['O'])@obj[0]['X']
    aright=(t[2][1]['A']-t[2][1]['W'])@obj[1]['X']
    assert abs(arm)>.13 and aright<-.3
    return dict(scaled_singular_values=S,augmented_singular_values=Sv,point_geometry_rank=17,scaled_rank_lower_guard=2e-5,scaled_sigma17_lower=float(S[16]-2e-5),
                nullity_with_air_free_rotor=7,rank_upper_basis=B,independent_matrix_vs_closed=match,
                residual_scaled=res,augmented_input_rows=U,physical_constraint=G,row_scale=scales,column_scale=COL,
                pivots=dict(left_OC_m=q['model_points'][0]['Cx'],right_OC_m=q['model_points'][1]['Cx'],
                 lower_three_row_determinant=[np.linalg.det(e['lower_j']) for e in obj],
                 lower_determinant_guard=2e-7,
                 left_steer_arm_m=arm,right_two_wheel_horizontal_separation_m=aright,track_m=k['track'],
                 explanation='主轮双缘锁两侧瞬时横倾，右主辅轮高度与侧滑差锁右 CPE 的俯仰和航向，右轮侧行锁右髋 Y。左轮非零纵向悬臂为转向枢轴。OC 负根、D 正切交根及踝锁定构成其余消元；空中轮相位是无接触自由量，按任务取零。'))

