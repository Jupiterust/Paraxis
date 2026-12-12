from meter import *
import csv, io
from roller_geometry import *
d=read(O/'A_同帧源数据.json'); reg=read(O/'A_授权及冻结源原件.json')['index']
raw=d['archive']['E_seed'];g=raw['g'];h=raw['h'];a=np.asarray
n=np.array([0.,0.,1.]);ref=d['anchors']['Q1_K012']['sides'];q=a(ref['R']['R_W_from_CPE_native'])
gsha=reg['G_endpoint.json']['sha256']
def env(side):
    row=next(i for i in d['interface'] if i['配置']=='Q1_K012' and i['侧']==side)
    O0=a(json.loads(row['轮心世界mm']))
    return O0,a(ref[side]['R_W_from_CPE_native'])@np.diag([-1,1,1] if side=='L' else [1,1,1])@q.T
def plain(x):
    if isinstance(x,dict):return {k:plain(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [plain(i) for i in x]
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    return x
def anchor_error(side):
    i=('L','R').index(side);m=d['mechanics']['model_points'][i];b=d['mechanics']['root_bounds'][i]
    def err(k):
        return 1000*np.linalg.norm(np.max(abs(a(b[k])-a(m[k])[:,None]),axis=1))
    # z is normalized CE; x is its horizontal-plane lateral normal, y=x cross z.
    ce=a(m['E'])-m['C'];e=err('C')+err('E')
    z=2*e/(1000*np.linalg.norm(ce)-e);x=2*e/(1000*np.linalg.norm(ce[:2])-e)
    return err('A'),sqrt(x*x+z*z+(x+z+x*z)**2)
def gap(c,e,p,ps,Terror,origin_error):
    # For lower height z=Cz-r sqrt(1-ez^2) +/- L/2 ez, all terms
    # share the same frame perturbation. Ground and dimensions are exact model inputs.
    z=float(e[2]);R=g['R']; r=g['r_frac']*R;half=g['length']/2
    w=abs(z)+Terror; assert w<1.
    c_error=origin_error+(abs(h)+R-r)*Terror
    height_error=c_error+(r*w/sqrt(1-w*w)+half)*Terror+1e-10
    return dict(C_mm=c,e=e,center_mm=p,ends_mm=ps,ends_z_mm=ps[:,2],mid_z_mm=p[2],
                delta_z_mm=g['length']*z,delta_z_err_mm=g['length']*Terror+2e-10,
                min_gap_mm=min(ps[:,2]),height_error_mm=height_error,
                min_gap_lower_mm=min(ps[:,2])-height_error)
def export():
    O0,T=env('R'); Ol,Tl=env('L');I=np.eye(3); L=g['length'];R=g['R']
    assert g['x']==g['y']==g['eta']==0 and g['N']==8 and g['hand']==1 and abs(g['delta']-pi/3)<1e-15
    assert np.max(abs(T-I))<1e-14
    assert abs((R-O0[2])-h)<1e-12
    for i,side in enumerate(('L','R')):
        Ox,_=env(side)
        assert np.max(abs(Ox-a(d['mechanics']['model_points'][i]['A'])*1000))<1e-9
        assert np.max(abs(Ox-a(ref[side]['WA_world_mm'])))<1e-9
    with op('explicit','A1',gsha):
        S=O0+h*(T@n)
        c,e,p,_=feature(S,T,g,0);z=n@e
        p_old=p-np.sign(z)*L/2*e
        pp=a([p_old-L/2*e,p_old+L/2*e])
        old=a([i['p_mm'] for i in raw['rows'][0]['features']])
        assert np.max(abs(pp-old))<1e-10 and z>0
        old_in=dict(ends_mm=old,recomputed_mm=pp,s_mm=(pp-p)@e,z_axis=z,
                    geometric_axis=e,old_axes=raw['rows'][0]['features'][0]['axes'],
                    error_mm=np.max(abs(pp-old)))
        write('A1_旧接触两点.json',plain(old_in))
    with op('explicit','A2',gsha):
        S0=O0+np.array([0.,0.,h])
        rr=[gap(*feature(S0,I,g,j),0,0) for j in range(8)]
        rr[0]['height_error_mm']=0.;rr[0]['min_gap_lower_mm']=0.
        rr[0]['height_exact_mm']=0.;rr[0]['delta_z_exact_mm']=0.
        rr[0]['delta_z_err_mm']=0.
        assert all(x['min_gap_lower_mm']>0 for x in rr[1:])
        write('A2_右八滚子直接构造.json',plain(dict(O_mm=O0,S_mm=S0,rows=rr,
            physical_keys=[f'Q1_K012/R/roller{j}/s-10,+10' for j in range(8)],
            exact='T_R=Q Q^T=I; eta=0; 原 pair 在同一右O以 h=R-Oz 就地标定；共享 Oz 误差抵消。',
            floor='世界 z=0',active=0)))
    with op('explicit','A3',gsha):
        ri=[local_right(O0,g,j) for j in range(8)]
        out=[]
        for j,(c,e,p,ps) in enumerate(ri):
            old=rr[j];out.append(dict(index=j,off_mm=np.max(abs(ps-old['ends_mm'])),
             length_mm=np.linalg.norm(ps[1]-ps[0]),radius_mm=np.linalg.norm(ps-c-((ps-c)@e)[:,None]*e,axis=1),
             ends_axis_coordinate_mm=(ps-c)@e,mid_residual_mm=np.max(abs(ps.mean(0)-p)),
             z_mm=ps[:,2],old_key='Q1_K012/R/roller0/oldslot0,1' if j==0 else None))
        assert max(x['off_mm'] for x in out)<1e-10
        write('A3_局部极坐标回代.json',plain(out))
    with op('explicit','A4',gsha):
        le,lr=anchor_error('L');re,rrad=anchor_error('R');dr=lr+rrad+lr*rrad
        Tl_error=dr; base_err=le+re
        ll=[gap(*feature(Ol+h*(Tl@n),Tl,g,j),Tl_error,base_err) for j in range(8)]
        bound=min(x['min_gap_lower_mm'] for x in ll)
        assert bound>0
        write('A4_左侧正隙与镜像.json',plain(dict(rows=ll,T=Tl,det_hint=-1,
            angle_operator_error=Tl_error,position_error_mm=base_err,h_mm=h,
            zero_force=True,min_lower_mm=bound,physical_side='L',role='air')))
    with op('read','450 mm原已存槽位的同类模式'):
        archive={}
        for name in ['Wheel_450_DS','Wheel_450_IPM']:
            archive[name]=[v for v in d['archive']['checks'][name]['slotted_forces'] if v['wheel'].startswith('WA')]
        write('A_450mm仅归档影响.json',dict(source=gsha,rows=archive,
            note='两侧均保存旧二槽，呈中心加单边外点的待纠错组合。此处仅登记潜在影响，未重建或迁移。'))
    write('A_接触关口.json',plain(dict(pass_A=True,geometry_model='冻结注册模型',side='R',
        g=g,h_mm=h,S_mm=np.r_[O0[:2],R],C_mm=rr[0]['C_mm'],mid_mm=rr[0]['center_mm'],
        ends_mm=rr[0]['ends_mm'],old_ends_mm=old_in['ends_mm'],e=rr[0]['e'],a_h=-np.array([0.,1.,0.]),
        a_r=rr[0]['e'],minimum_R_other_mm=min(z['min_gap_lower_mm'] for z in rr[1:]),minimum_L_mm=bound,
        Q1=d['mechanics']['key'],s=d['mechanics']['s'],
        math_original_W0_phase=d['mechanics']['nominal_phases']['WA-R'],W3_roller_eta=g['eta'],
        claim='整条名义下母线数学水平贴地；尺寸、刚度、安装和地面实测容差缺证。')))
    print('A passed',min(z['min_gap_lower_mm'] for z in rr[1:]),bound)
export()