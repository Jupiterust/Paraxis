"""Same-point scalar enclosures and original signed-window rows."""
from a_check import *

def I(x,e=0):
    return iv.mpf(float(x))+iv.mpf([-float(e),float(e)])

def span(x):
    return [np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)]

def qi(q,i,name,j):
    return iv.mpf(q['root_bounds'][i][name][j])

def dot(a0,b0):
    return sum(p*q for p,q in zip(a0,b0))

def cross(x,y):
    return [x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]

def det(M):
    return dot(M[0],cross(M[1],M[2]))

def scalars(t,k,q,u):
    b,R,P,hs,lg=t
    vr=u[3:6]
    J=[]
    for i in (0,1):
        J.append(cross(vr,[qi(q,i,'O',j)-I(b[j],4e-9) for j in range(3)]))
    vb=[u[0]*I(.001),-J[1][1],u[1]*I(.001)]
    FT=[]
    for i,h0 in enumerate(hs):
        h=I(h0,q['proof']['endpoint_chi_source_error_bound']+q['proof']['chi_Taylor_tail_rad']+2e-12) if i==0 else I(0)
        U=[iv.cos(h),iv.sin(h),I(0)]
        Y=[-U[1],U[0],I(0)]
        d={p:[qi(q,i,p,j)-qi(q,i,'O',j) for j in range(3)] for p in 'CWE'}
        leg=[x-y for x,y in zip(d['E'],d['C'])]
        arm=dot(d['W'],U)
        cx=dot(d['C'],U)
        vO=[vv+dw for vv,dw in zip(vb,J[i])]
        dh=-dot(vO,Y)/arm if i==0 else I(0)
        p=-leg[2]/leg[0]
        T=p*U[0]
        Tp=(1+p*p)*U[0]*u[2]*(1-i)-p*U[1]*dh
        zm=-I(k['CE'],1e-9)*Tp/((1+T*T)*iv.sqrt(1+T*T))
        xm=T*zm
        czp=-vO[2]-I(k['w'],1e-9)*zm
        cxp=-d['C'][2]*czp/cx
        E=[vO[j]+(cxp+xm)*U[j]+dot(d['E'],U)*dh*Y[j] for j in range(3)]
        E[2]+=czp+zm
        FT.append(E)
    # Same continuous logarithm. Outward interval uses Bernoulli remainder
    # |c−1/12−r²/720−r⁴/30240|<1e−18 on this archived ball.
    logv=[I(v,2e-9) for v in lg]
    logx=cross(logv,vr)
    logxx=cross(logv,logx)
    rr=dot(logv,logv)
    c=1/iv.mpf(12)+rr/720+rr*rr/30240+I(0,1e-18)
    logp=[(a0-.5*b0+c*c0)*180/iv.pi for a0,b0,c0 in zip(vr,logx,logxx)]
    return [-1000*FT[0][2],1000*(FT[0][0]-FT[1][0]),-1000*vb[0],1000*FT[0][0],logp[2]],FT,vb,logp

def direction_intervals(t,k,q,plan):
    C=[]
    for j in range(6):
        v=[I(j==i) for i in range(6)]
        C.append(scalars(t,k,q,v)[0])
    K=list(zip(*C))
    u0=list(map(I,plan['fixed_full_input'][:6]))
    a0=dot(K[0],u0)
    u0=[u/a0 for u in u0]
    refs=dot(K[1],u0)
    J=[K[0],K[1],[x-y for x,y in zip(K[2],K[3])]]
    yes=[0,2,5]
    no=[1,3,4]
    Mat=[[row[i] for i in yes] for row in J]
    d=det(Mat)
    assert float(d.a)*float(d.b)>0.
    cs={'原路线延续':u0}
    for key,roll in [('升降偏航协调',u0[3]),('横滚协同',u0[3]-u0[5]/32)]:
        u=u0.copy()
        u[1],u[3],u[4]=u0[1]*.75,roll,u0[4]
        rhs=[v-sum(row[i]*u[i] for i in no) for row,v in zip(J,[I(1),refs,I(0)])]
        for j,index in enumerate(yes):
            u[index]=det([[rhs[r] if h==j else Mat[r][h] for h in range(3)] for r in range(3)])/d
        cs[key]=u
    pre=scalars(t,k,q,u0)[0]
    out={}
    for key,u in cs.items():
        vals,feet,body,lg=scalars(t,k,q,u)
        out[key]=dict(input_bounds=list(map(span,u)),metrics_bounds=list(map(span,vals)),
            feet_rate_bounds_m=[list(map(span,f)) for f in feet],body_rate_bounds_m=list(map(span,body)),
            log_rate_bounds_deg=list(map(span,lg)),delta_kappa=span(pre[4]-vals[4]),
            rB_minus_baseline=span(vals[2]-pre[2]),rL_minus_baseline=span(vals[3]-pre[3]))
    return out,dict(det_bounds=span(d),matrix_bounds=[list(map(span,row)) for row in Mat],
       interval_source='Q1已有标量坐标界；机身平移算子4 nm，旋转对数分量2 nrad，原长度1 nm，从原冻结导数使用外向50位标量算术，没有试点、严格区间盒或配载。等收差由同一个系数系统识别，数值区间仅作显示与排序。')

def n16_map(r,ap,t,q,k,i):
    item=next(x for x in ap['appendix'] if int(x['id'])==25)
    configs=list(csv.DictReader(r.t(item['path'],'N16物理轴、E0、杆长及眼点').splitlines()))
    spec=next(z for z in configs if z['seed']=='N16' and z['side']=='LR'[i])
    get=lambda name: a(json.loads(spec[name]))
    axis=get('crank_axes_math')
    arms=get('output_crank_eye_E0_m')-get('drive_station_midpoints_m')
    sign=get('theta_to_physical_sign')
    spin=np.deg2rad(a(q['N16_angle_deg'][2*i:2*i+2]))*sign
    C,D,E=[t[2][i][s] for s in 'CDE']
    kap=np.arctan2(-(E-C)[2],(E-C)@yaw(t[3][i]))
    pitch=kap-k['chart_neutral_pitch_rad'][i]
    pitch_rot=Rotation.from_euler('y',-pitch).as_matrix()
    eyes0=a([[0,(1-2*i)*.030,-.030],[0,-(1-2*i)*.030,-.030]])
    V=eyes0@pitch_rot.T
    rod0=V-get('drive_station_midpoints_m')
    rod_len=get('L_eye_mm')*.001
    rotarms=arms*np.cos(spin)[:,None]+np.cross(axis,arms)*np.sin(spin)[:,None]
    curve=np.cross(axis,rotarms)
    direction=(rod0-rotarms)/rod_len[:,None]
    eye_pitch=np.cross([0.,-1.,0.],V)
    eye_roll=np.cross(-(1-2*i)*pitch_rot[:,0],(eyes0-.014*UP)@pitch_rot.T)
    G=np.stack((np.einsum('ij,ij->i',direction,eye_pitch),np.einsum('ij,ij->i',direction,eye_roll)),axis=1)
    B=np.einsum('ij,ij->i',direction,curve)
    assert np.array_equal(np.sign(B),get('E0_branch'))
    assert mx(np.linalg.norm(rod0-rotarms,axis=1)-rod_len)<1e-12
    assert mx(B**2*rod_len**2-q['N16_proxies'][i]['N16_end_Disc_m4'])<1e-12
    assert abs(np.linalg.svd(G,compute_uv=False)[-1]-q['N16_proxies'][i]['resolution']['min_A'])<1e-12
    return dict(phase=spin,curve=curve,arms=rotarms,L=rod_len,dir=direction,
          G=G,B=B,gain=sign*G[:,0]/B,pitch=pitch,eye_vel=eye_pitch,roll_vector=eye_roll,eyes=V)

def window_rows(t,k,q,ref,obj,records,nmap,cs,intervals):
    b,R,P,hs,lg=t
    curves={}
    for name,u in cs.items():
        v,d=explicit(t,k,q,u)
        curves[name]=(v,d)
    res=[]
    vm0=a(q['window']['foot_offset_world_mm'])
    b0=q['window']['body_xyz_mm']
    angles=np.rad2deg(lg)
    def put(key,x,unit,rate,error=None,source='',mode='内部'):
        # Source position error comes from Q1 intervals (up to 10.9 nm)
        # plus fixed-reference/cylindrical reconstruction allowance. For
        # derived branch functions the caller passes direct local bounds.
        if error is None:
            error={'mm':.00005,'deg':.00005,'rad':1e-6,'unit':5e-6,'m2':2e-8,'m4':2e-9,'m/rad':5e-8}[unit]
        rate=tuple(rate) if isinstance(rate,(list,tuple,np.ndarray)) else (rate,rate)
        rg={'mm':3e-4,'deg':5e-5,'rad':1e-6,'unit':5e-6,'m2':2e-8,'m4':2e-9,'m/rad':5e-8}[unit]
        rr=[float(rate[0])-rg,float(rate[1])+rg]
        if mode=='活动':
            rr=[0.,0.]
        lower=float(x-error) if mode=='内部' else None
        cons=-rr[0]
        step=lower/(4*cons) if mode=='内部' and lower>0 and cons>0 else None
        res.append(dict(direction=name,row=key,unit=unit,nominal_margin=x,margin_lower=lower,
              margin_rate_lower=rr[0],margin_rate_upper=rr[1],consumption_upper=cons,quarter_limit_mm=step,
              category=mode,source=source))
    def pair(key,x,lim,unit,rate,source=''):
        bounds=tuple(rate) if isinstance(rate,(list,tuple,np.ndarray)) else (rate,rate)
        put(key+'+',lim-x,unit,(-bounds[1],-bounds[0]),source=source)
        put(key+'-',lim+x,unit,bounds,source=source)

    for name,(v,d) in curves.items():
        E=intervals[name]
        for j,xyz in enumerate('XYZ'):
            pair('机身平移/'+xyz,b0[j],20.,'mm',a(E['body_rate_bounds_m'][j])*1000,'固定C1参考；世界坐标')
            pair('机身旋转对数/'+xyz,angles[j],3.,'deg',E['log_rate_bounds_deg'][j],'世界左雅可比逆，对原C1参考')
        for i,p in enumerate(P):
            side='LR'[i]
            j0=6+4*i
            l0=15+3*i
            model=obj[i]
            for j,xyz in enumerate('XYZ'):
                pair(side+'足参考点/'+xyz,vm0[i,j],20.,'mm',a(E['feet_rate_bounds_m'][i][j])*1000,'固定C1几何参考')
            for j,xyz in enumerate(('Roll','Pitch','相对Yaw')):
                rate=np.rad2deg(v[l0]) if j==1 else 0.
                pair(side+'踝/'+xyz,q['local_ankle_deg'][i][j],[30.,110.,.05][j],'deg',rate,
                     '相对Yaw和Roll由水平及主轮活动行锁定；历史数值窗')
            for j,link in enumerate('CD'):
                th=q['theta_deg'][i][j]-90.
                thd=v[j0+2*j+1]
                pair(side+f'/G{j+1} θ',th,10.,'deg',np.rad2deg(thd),'上组固定αβ与真实耦合局部角')
                gain,carg,al,be,t0=model['upper'][j]
                for ol in (0,1):
                    rate=v[j0+2*j]+gain[ol]*thd
                    pair(side+f'_M{2*j+ol+1}',q['upper_motor_deg'][4*i+2*j+ol],49.,'deg',np.rad2deg(rate),'腿轴相对归档零位')
                    carg_prime=-gain[ol]*np.sqrt(1-carg[ol]**2)
                    put(side+f'/G{j+1}球面分支{ol}',1-abs(carg[ol]),'unit',
                        -np.sign(carg[ol])*carg_prime*thd,source='sin(acos C)>0，用1−|C|等价保留闭环实根')
                J=np.c_[np.ones(2),gain]
                s=np.linalg.svd(J,compute_uv=False)[-1]
                # ∂h/∂θ by product rule on numerator/denominator.
                num=a([-1.,1.])*np.cos(be)+np.cos(al)*np.cos(t0)
                cp=-gain*np.sqrt(1-carg*carg)
                gp=gain*(-2/np.tan(t0)+carg*cp/(1-carg*carg))-np.cos(al)*np.sin(t0)/(np.sin(be)*np.sin(t0)**2*np.sqrt(1-carg*carg))
                bound=np.linalg.norm(gp)*abs(thd)
                put(side+f'/G{j+1}最小奇异值',s-.001,'unit',[-bound,bound],source='Weyl算子范数界')
            for key in 'CDP':
                put(side+'/'+key+'离地代理',1000*p[key][2]-6.95,'mm',1000*d[i][key][2],source='冻结腿点代理，不赋接触力')
            put(side+'/完整足底下包络',1000*(p['E'][2]-.05),'mm',1000*d[i]['E'][2],source='足板实际材料、两面水平')
            lo,hi=q['root_bounds'][i]['Cdisc']
            c=P[i]['C']-P[i]['O']
            put(side+'/OC负根余量',cl:=q['model_points'][i]['Cx']**2,'m2',-2*c[2]*(d[i]['C'][2]-d[i]['O'][2]),
                error=max(cl-lo,hi-cl)+1e-10,source='OC²−Cz²')
            p0=p['P']-p['O']
            lp=np.linalg.norm(p0)
            lpd=p0@(d[i]['P']-d[i]['O'])/lp
            lo,hi=q['root_bounds'][i]['Ddisc']
            f=(k['OD']**2-k['DP']**2+lp*lp)/(2*lp)
            df=(.5-(k['OD']**2-k['DP']**2)/(2*lp*lp))*lpd
            disc=q['model_points'][i]['Ddisc']
            put(side+'/D有向交圆判别式',disc,'m2',-2*f*df,error=max(disc-lo,hi-disc)+1e-10,source='OD²−along² 且分支符号+')
            v1=p['C']-p['P']
            v2=p['D']-p['P']
            sint=np.linalg.norm(np.cross(v1,v2))/(k['CP']*k['DP'])
            vd1=d[i]['C']-d[i]['P']
            vd2=d[i]['D']-d[i]['P']
            dr=np.cross(vd1,v2)+np.cross(v1,vd2)
            sd=np.cross(v1,v2)@dr/(k['CP']*k['DP']*np.linalg.norm(np.cross(v1,v2)))
            put(side+'/下部传动正弦',sint-.012,'unit',sd,source='现有下部几何验收')
            n=nmap[i]
            crank_rate=n['gain']*v[l0]
            direction_rate=(n['eye_vel']*v[l0]-n['curve']*(crank_rate*(1-2*np.arange(2)))[:,None])/n['L'][:,None]
            pp2=np.cross([0.,-1.,0.],n['eye_vel'])
            ar2=np.cross([0.,1.,0.],n['curve'])
            dB=np.sum(direction_rate*n['curve'],axis=1)+np.sum(n['dir']*ar2,axis=1)*crank_rate*(1-2*np.arange(2))
            dG0=np.sum(direction_rate*n['eye_vel'],axis=1)+np.sum(n['dir']*pp2,axis=1)*v[l0]
            rollv_rate=np.cross([0.,-1.,0.],n['roll_vector'])
            dG1=np.sum(direction_rate*n['roll_vector'],axis=1)+np.sum(n['dir']*rollv_rate,axis=1)*v[l0]
            for j in (0,1):
                pair(side+f'_N16_{j+1}/数值支路展开',q['N16_angle_deg'][2*i+j],180.,'deg',np.rad2deg(crank_rate[j]),
                     '仅软件原±180读角支路，实际硬止挡待证')
                put(side+f'/N16曲柄{j+1}支路',n['B'][j]-1e-11,'m/rad',dB[j],source='N16定长杆眼心闭环原B符号+')
                disc=q['N16_proxies'][i]['N16_end_Disc_m4'][j]
                put(side+f'/N16曲柄{j+1}判别式',disc,'m4',2*n['B'][j]*n['L'][j]**2*dB[j],source='原逆运动判别式=(B×杆长)²')
            bound=np.linalg.norm(np.column_stack((dG0,dG1)))
            put(side+'/N16输出雅可比σ最小',np.linalg.svd(n['G'],compute_uv=False)[-1]-1e-11,'m/rad',
                [-bound,bound],source='冻结Pitch、Roll雅可比，Weyl算子范数上界')

        for rr in records:
            rate=rr['row']@v
            if rr['kind']=='严格内点':
                j=int(rr['key'].split('/')[1])
                z=q['end_wheels'][1]['contact_xyz_m'][j][2]
                put(rr['key'],1000*z,'mm',1000*rate,source='WA-L保持正隙；相对轴不转')
            else:
                assert abs(rate)<1e-11
                put(rr['key'],0.,'m/rad',0.,error=0,source='活动行解析相容；有限恢复须重解滚动相位',mode='活动')
        put('相对纵向偏差正支',q['target_quantities'][1],'mm',-1*a(E['metrics_bounds'][1])[::-1],source='远离D绝对值折点')
        for i in (0,1):
            space=q['N16_proxies'][i]['space']
            side='LR'[i]
            # The archived proxy is evaluated as distance between physical
            # primitives or a half-space. A centerline segment velocity is
            # bounded by its endpoint velocities. For proxy coordinates
            # rigid on the host, angular speed times a 1.5 m lever arm
            # covers all archived line and envelope points at this pose.
            hvel=[]
            for j,leg in enumerate(d):
                line=max(np.linalg.norm(leg[x]) for x in 'OCDPEWA')
                host=np.linalg.norm(leg['omega'])
                armmag=(np.max(abs(nmap[j]['gain']))*abs(v[15+3*j]))*.024
                foot=abs(v[16+3*j])
                hvel.append(line+1.5*(host+foot)+armmag)
            vel_bound=1000*(hvel[i]+max(hvel))
            put(side+'/整杆分侧代理',space['min_side_mm'],'mm',[-vel_bound,vel_bound],
                 source='原分侧半空间；刚体和杆眼端点的速度范数界')
            for j,row in enumerate(space['by_pair_axis']):
                put(side+f'/中心线代理/{j}/{row["piece"]}/{row["rod"]}/{row["obstacle"]}',row['lower_mm'],'mm',
                    [-vel_bound,vel_bound],source='原中心线筛查净空下界；位移Hausdorff界')
            for tag in ('segment_tight','structure_tight','tool_tight'):
                row=space[tag]
                put(side+'/'+tag+'/'+row['obstacle'],row['residual_proxy_lower_mm'],'mm',[-vel_bound,vel_bound],
                    source='附录代理证据；实体装配、公差、工具及横桥/CPE保留待证',mode='工程记录，不参加放行')
            put(side+'/实际止挡',None,'deg',0.,source='无实测上界，数学原窗依据按独立行验收',mode='工程记录，不参加放行')

    return res

