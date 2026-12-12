"""Reassemble physical axes, differentiated five-bar and N16 eye constraints."""
from ledger import *
from inputs_a import F,G,S
import csv,math
import numpy as np
from scipy.spatial.transform import Rotation

X,Y,Z=np.eye(3)
N=24
I=np.eye(N)
def A(x):return np.asarray(x,dtype=float)
def mmax(x):return float(np.max(np.abs(x),initial=0.))
def skew(x):
    a,b,c=x
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0.]])
def crossm(vec,mat):return skew(vec)@mat
def unit(x):return x/np.linalg.norm(x)
def cramer(M,r):
    a,b,c=M
    cof=np.column_stack((np.cross(b,c),np.cross(c,a),np.cross(a,b)))
    det=a@cof[:,0]
    assert abs(det)>.01
    return cof@r/det,det
def dump(x):
    if isinstance(x,dict):return {k:dump(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [dump(v) for v in x]
    if isinstance(x,(np.ndarray,np.generic)):return x.tolist()
    return x

def sources(m):
    reg=load(O/'A_输入与坐标注册.json')
    fd={Path(x['path']).name:x for x in reg['files']}
    m.emit('cache',path=str(O/'A_输入与坐标注册.json'),source=sha((O/'A_输入与坐标注册.json').read_bytes()))
    def raw(n):
        row=fd[n];p=Path(row['path']);b=p.read_bytes()
        assert sha(b)==row['sha256']
        m.emit('cache',path=str(p),source=row['sha256'])
        return b.decode('utf-8-sig')
    def js(n):return json.loads(raw(n))
    import io
    return dict(q=js('B_唯一端点四项改善与滚动.json'),old=js('A_Q1速度和三域.json'),g=js('G_endpoint.json'),
        cad=js('02_坐标与运动副表.json'),axis=js('P0_02_关节安装面与质量.json'),
        n16=list(csv.DictReader(io.StringIO(raw('B_冻结种子杆长与分支.csv')))),
        lengths=js('A_状态与指纹.json')['frozen_geometry'],board=js(next(n for n in fd if n.endswith('geojson'))),
        b11=js('B_符号阈值下偏航零值与恢复证书.json'),b02=js('B_完整查询与十二轴证书.json'),reg=fd)

def world(q):
    b=A(q['body'])
    def rot(z):return Rotation.from_euler('xyz',A(z)[2:5]*[1,-1,1])
    R=rot(b)
    theta=(R*rot(q['body_world_ref_m']).inv()).as_rotvec()
    assert mmax(np.rad2deg(theta)-q['window']['body_rotation_deg'])<1e-12
    return b[[0,1,5]],R.as_matrix(),theta,rot(q['body_world_ref_m']).as_matrix()
def upper(r,q,v,hip,own,ang,geom,cad,side,gi,method):
    # Basis compares positive motor rotation about CAD +X, which the
    # native installation explicitly maps to math -Y on both modules.
    w=own.T@r
    th=math.atan2(np.linalg.norm(w[[0,2]]),w[1]); ph=math.atan2(w[0],-w[2])
    l=np.linalg.norm(r)
    dirs=np.array([[np.sin(th)*np.cos(ph),0,np.sin(th)*np.sin(ph)],
       [np.cos(th)*np.sin(ph),-np.sin(th),-np.cos(th)*np.cos(ph)]])*l
    jq=own@dirs.T
    vv=hip-skew(r)@ang
    offs=6+(0 if side=='L' else 4)+gi*2
    vv[:,offs:offs+2]=jq
    ray=r/l
    dw=jq/l@I[offs:offs+2]
    phor=np.array([math.sin(ph),0,-math.cos(ph)])
    sg=[-1,1]
    al,be=np.deg2rad([(60,50),(65,45)][gi])
    group=f'G{gi+1}'
    rows=[]; detail=[]
    for z,j in enumerate(('J1','J5')):
        data=next(t for t in cad['joints'] if t['id']==f'{side}.{group}.{j}')
        axes=own@A(data['unit_axis_math'])
        assert mmax(axes+own[:,1])<1e-12
        c=(-np.cos(al)-sg[z]*np.cos(be)*np.cos(th))/(np.sin(be)*np.sin(th))
        assert abs(c)<.9
        outer=own@(sg[z]*np.cos(be)*Y+np.sin(be)*Rotation.from_rotvec(math.acos(c)*Y).apply(phor))
        fix=np.dot(np.cross(axes,outer),ray)
        assert abs(fix)>.2
        # Separate the passive screw columns at outer and J3. The output
        # angular representative ray × raydot is sufficient since J3
        # spin lives in the passive subspace along ray.
        if method==0:
            so=np.cross(outer,ray)
            yz=skew(ray)@dw
            row=so@yz/(so@axes)
        else:
            row=-(outer@dw)/fix
        assert abs(outer@ray+math.cos(al))<1e-12
        rows.append(row)
        detail.append(dict(axis=data['id'],drive=data['point_role'],host='机身',output='主动法兰',
           world_axis=axes,hinge_offset_math_m=A(data['point_math_mm'])/1000,rotation_axis_outer_world=outer,
           J3_world=ray,branch_column=fix,closure='投影 n=outer×J3 消去两被动螺旋；独核固定夹角微分',
           source_source=data['evidence_file'],native_CAD_positive=data['axis_direction'],
           modeled_fixed_degrees=[math.degrees(al),math.degrees(be)],range_status='数学模型，实机止挡未知'))
    return vv,rows,detail

def physical(src,method):
    q,k=src['q'],src['lengths']
    b,R,theta,ref=world(q)
    ang=I[3:6]
    pts=[]; motors=[]; cards=[]; special=[]; rim=[]; base=[]; H=[]; feet=[]; geom=[]
    Eeq=[];Ek=[]
    arms=[{n:A(v) for n,v in d.items() if n in 'OCDPEWA'} for d in q['model_points']]
    for i,side in enumerate('LR'):
        p=arms[i];o,c,d,g,e,w,a=[p[n] for n in 'OCDPEWA']
        hip=I[:3]-skew(o-b)@ang
        U,uc,dc=upper(c-o,q,None,hip,R,ang,k,src['axis'],side,0,method)
        V,ud,dd=upper(d-o,q,None,hip,R,ang,k,src['axis'],side,1,method)
        motors+=uc+ud;cards+=dc+dd
        shaft=A(q['end_wheels'][2*i]['axis'])
        rc,rd=c-o,d-o
        cr=np.cross(rc,rd)
        dn=np.sign(cr@shaft)*(np.eye(3)-np.outer(shaft,shaft))@(-skew(rd)@(U-hip)+skew(rc)@(V-hip))/np.linalg.norm(cr)
        mat=A([g-c,g-d,shaft])
        rhs=A([(g-c)@U,(g-d)@V,shaft@hip-(g-o)@dn])
        if method:
            Pg,det=cramer(mat,rhs)
        else:
            # Inverse the same geometry by resolving the two center distances
            # within the moving plane rather than inverting a black box.
            vloc=(shaft@hip-(g-o)@dn)
            cx=unit(e-c);cz=np.cross(cx,-shaft)
            A1=(g-c)@cx; A2=(g-c)@cz; B1=(g-d)@cx; B2=(g-d)@cz
            rr=(g-c)@U-((g-c)@shaft)*vloc
            ss=(g-d)@V-((g-d)@shaft)*vloc
            det=A1*B2-A2*B1
            assert abs(det)>.01
            Pg=np.outer(shaft,vloc)+np.outer(cx,(rr*B2-A2*ss)/det)+np.outer(cz,(A1*ss-rr*B1)/det)
        assert mmax(mat@Pg-rhs)<1e-14
        tx=(e-c)/k['CE']; by=-shaft; bz=np.cross(tx,by)
        vtx=(Pg-U)/k['CP']; dby=-dn
        dbz=-skew(by)@vtx+skew(tx)@dby
        omega=.5*(skew(tx)@vtx+skew(by)@dby+skew(bz)@dbz)
        E=U+k['CE']*vtx
        W=U+k['w']*k['CE']*vtx
        Aux=U+k['aux'][0]*vtx+k['aux'][1]*(-skew(tx)@dn+skew(shaft)@vtx)
        chi=math.atan2(shaft[0],-shaft[1])
        soleR=Rotation.from_rotvec([0,0,chi]).as_matrix()
        iw=14+i*3
        Eeq.extend(omega-soleR@I[iw:iw+3]);Ek.extend([side+'/水平踝/角'+j for j in 'xyz'])
        Vsole=E-np.outer(.014*soleR[:,1],I[iw])
        feet.append(Vsole)
        pfe=next(t for t in src['board']['features'] if t['properties'].get('profile')=='HPT_slot32' and t['properties']['physical_leg']==side)
        pol=A(pfe['geometry']['coordinates'][0][:-1])*.001
        material=np.c_[pol,np.full(len(pol),pfe['properties']['z_contact_mm']*.001)]@soleR.T
        matrows=[Vsole+np.outer(np.cross(Z,pm),I[iw+2]) for pm in material]
        assert mmax(A(matrows)[:,2]-Vsole[2])<1e-15
        dR=q['local_ankle_deg'][i][1]*np.pi/180
        py=Rotation.from_rotvec(-dR*Y).as_matrix()
        Rx=soleR@py.T
        target=next(r for r in src['n16'] if r['seed']=='N16' and r['side']==side)
        get=lambda n:A(json.loads(target[n]))
        origin=get('drive_station_midpoints_m'); rawax=get('crank_axes_math'); outax=get('physical_drive_axis')
        signs=get('theta_to_physical_sign'); assert mmax(outax-signs[:,None]*rawax)<1e-13
        start=get('output_crank_eye_E0_m')-origin
        crdeg=A(q['N16_angle_deg'][2*i:2*i+2])*np.pi/180
        eyeraw=np.array([[0,(1-2*i)*.030,-.030],[0,-(1-2*i)*.030,-.030]])
        eye=eyeraw@py.T
        arm=Rotation.from_rotvec(outax*crdeg[:,None]).apply(start)
        for z in (0,1):
            connect=eye[z]-origin[z]-arm[z]
            span=np.linalg.norm(connect)
            assert abs(span-get('L_eye_mm')[z]/1000)<1e-12
            assert abs(span-.3157064308802319)<1e-12
            ceye=origin[z]+arm[z]
            n=connect/span
            pivot=n@np.cross(outax[z],arm[z])
            assert abs(pivot)>.02
            if method==0:
                # Ground-independent endpoint twist in world frame.
                Bsys=(Rx@eye[z],Rx@ceye,Rx@n,Rx@outax[z],Rx@arm[z])
                ee,ce,nn,u,ar=Bsys
                wp=np.cross(-soleR[:,1],ee)
                wr=np.cross(-soleR[:,0],ee-.014*Z)
                diff=np.outer(wp,I[iw+1])+np.outer(wr,I[iw])
                row=nn@diff/(nn@np.cross(u,ar))
            else:
                wp=np.cross(-Y,eye[z])
                wr=np.cross(-(py@X),py@(eyeraw[z]-.014*Z))
                row=((n@wp)*I[iw+1]+(n@wr)*I[iw])/pivot
            special.append(row)
            cards.append(dict(axis=f'{side}_N16_{z+1}',drive=f'{side}_N16_{z+1}',host='CPE执行器座',output='物理外向曲柄',
                world_axis=Rx@outax[z],physical_outward_comp=outax[z],
                physical_world_origin_m=e+Rx@origin[z],curve_world_m=e+Rx@ceye,plate_eye_world_m=e+Rx@eye[z],
                eye_center_distance_m=span,closure_pivot_m_per_rad=pivot,closure='定长杆两端速度差投影；含14 mm有向Roll偏置',
                native_CAD_positive='theta_to_physical_sign'))
        P={'O':hip,'C':U,'D':V,'P':Pg,'E':E,'W':W,'A':Aux}
        obj=dict(P=P,omega=omega,sole=Vsole,mat=matrows,world=p,shaft=shaft)
        pts.append(obj)
        card=q['end_wheels'][2*i]; cen=A(card['center']); contact=A(card['contact_xyz_m'][0])
        assert mmax(cen-w)<1e-13
        def speed(arm):return W-skew(arm)@omega+np.outer(np.cross(shaft,arm),I[20+2*i])
        pos=contact-cen
        vel=speed(pos)
        for j,row in zip('xyz',vel):Eeq.append(row);Ek.append(card['wheel']+'/中心/'+j)
        ri=[speed(-card['radius']*Z+s*.014*shaft)[2] for s in (-1,1)]
        rim.extend(ri)
        Eeq.append((ri[0]-ri[1])/.028);Ek.append(card['wheel']+'/双轮缘相容')
        assert mmax(ri[0]+ri[1]-2*vel[2])<1e-14
        H.append(I[20+2*i])
    # Absolute log about source reference expressed in world basis.
    t2=theta@theta;c=1/12+t2/720+t2**2/30240
    if method:
        th=ref.T@theta
        # Body rate and right inverse. Transport its result back to the
        # archived world-aligned log coordinates.
        J=ref@(np.eye(3)+.5*skew(th)+c*skew(th)@skew(th))@R.T
    else:J=np.eye(3)-.5*skew(theta)+c*skew(theta)@skew(theta)
    L,Rp=pts
    ce=L['world']['E']-L['world']['C']; dce=L['P']['E']-L['P']['C']
    gamma=(-ce[0]*dce[2]+ce[2]*dce[0])/(ce[0]**2+ce[2]**2)
    T=np.array([-1000*feet[0][2],1000*(feet[0][0]-feet[1][0]),-1000*I[0],1000*feet[0][0],
                np.rad2deg(J[2])@ang,np.rad2deg(J[0])@ang,I[5]])
    obs=np.array([1000*I[0],1000*I[2],gamma,*I[3:6]])
    cardset=sorted(cards,key=lambda z:(not ('.G' in z['axis']),z['axis']))
    return dict(ports=A(motors+special),hub=A(H),obs=obs,task=T,eq=A(Eeq),ek=Ek,rim=A(rim),
                legs=pts,cards=cardset,theta=theta)

def assemble(src,geo,model):
    R=geo['legs'][1];q=src['q']
    rows=list(geo['eq']);labels=list(geo['ek'])
    n=24
    if model=='W0':
        w=q['end_wheels'][3];S=A(w['center']);ax=A(w['axis'])
        f=[dict(p_mm=A(p)*1000,axes=[dict(unit=ax,origin_mm=S*1000)],index=i) for i,p in enumerate(w['contact_xyz_m'])]
        port=[23]
        other=['右辅轮刚性共相位']
        air={'state':'WA-L绝对相位未定，固定相对自由相位代表为0'}
    else:
        seed=src['g'][model]['E_seed']
        assert seed['id']==0 and seed['config']=='Q1_K012'
        r,l=[next(x for x in seed['rows'] if x['side']==y) for y in 'RL']
        assert r['mode']=='contact' and abs(r['gap_mm'])<1e-8 and l['gap_mm']>0
        f=r['features']
        names={'W1':['竖轴回转','轮轴自转'],'W2':['球座自由X','球座自由Y','球座自由Z'],'W3':['轮毂自转','当值滚子自转']}
        if model=='W3':
            roller=A(f[0]['axes'][1]['origin_mm'])
            axis=A(f[0]['axes'][1]['unit'])
            assert abs(axis@Z)<1e-12
            rr=seed['g']['R']*seed['g']['r_frac']
            physical=[roller-rr*Z+s*seed['g']['length']/2*axis for s in (-1,1)]
            store=dict(archived_points_mm=[x['p_mm'] for x in f],reconstructed_endpoints_mm=physical,
                       roof_midpoint_mm=roller-rr*Z,source='G_endpoint.json / W3 / E_seed / rows R / feature index 0',
                       issue='档案一端实际为母线中心，其余端超出名义20 mm滚子半轴长。严格原始两端与物理端点未能配准。')
            if max(min(np.linalg.norm(p-A(x['p_mm'])) for x in f) for p in physical)>1e-6:
                return dict(blocker=dump(store))
        other=names[model]
        n=24+len(other)-1
        port=list(range(23,n))
        air={'state':'左空轮轴与相位保留为零载自由参数，代表取0，不计形状','axes':l['features'][0]['axes']}
    def widen(a):return np.pad(a,((0,0),(0,n-24)))
    rows=list(widen(A(rows)))
    for j,ft in enumerate(f):
        p=A(ft['p_mm'])/1000
        e=R['P']['A']-skew(p-R['world']['A'])@R['omega']
        m=widen(e)
        for k,node in zip(port,ft['axes']):
            m[:,k]=np.cross(A(node['unit']),p-A(node['origin_mm'])/1000)
        rows.extend(m);labels.extend([f'{model}/右辅助触点{j}/{x}' for x in 'xyz'])
    return dict(eq=A(rows),ek=labels,ports=widen(geo['ports']),hub=widen(geo['hub']),obs=widen(geo['obs']),
       task=widen(geo['task']),rim=widen(geo['rim']),air=air,passive=other,contact=f,model=model)
