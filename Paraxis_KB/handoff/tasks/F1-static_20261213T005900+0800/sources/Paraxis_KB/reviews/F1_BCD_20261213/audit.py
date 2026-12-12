"""A1 read-only audit of archived Z/P/H records. Run on the original Windows tree without -O. JSON to stdout."""
from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parents[3]
k=root/Path('Paraxis_KB')
e={x['id'].split(':',1)[1]:root/x['relative_path'] for x in map(json.loads,(k/'index/evidence.jsonl').read_text('utf8').splitlines())}
t=e['dual-book'].parent
f=t.parent
a,b,c,d=[next(t.glob(x+'包_*' if x!='A' else 'A包_执行前验收')) for x in 'ABCD']
def rd(p):return p.read_text('utf-8-sig')
def j(p):return json.loads(rd(p))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
import csv, zipfile, math
import numpy as np
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('assertions required')
def meta(p):return dict(bytes=p.stat().st_size,sha256=sha(p))
def rows(p):return list(csv.DictReader(rd(p).splitlines()))
def npz(p):
    with np.load(p,allow_pickle=False) as z:return {n:z[n] for n in z}
def same(x,y):assert np.array_equal(x,y)
def close(x,y,tol=1e-12):
    delta=np.max(np.abs(np.asarray(x)-np.asarray(y)))
    assert delta<=tol, (delta,tol)
def up(q):
    y=float(q)
    return math.nextafter(y,math.inf) if y<q else y
def dn(q):return -up(-q)
def dot(row,x):return sum(Q(float(i))*v for i,v in zip(row,x,strict=True) if i)
key='A/F1/+16mm/W0/51'
assert sha(e['dual-book'])=='3BA0BD59855FB6FA89B84DA19E0E0AE0ADB0D87C172CBCF57056C18F8092C48C'
audit={'book':meta(e['dual-book']),'packages':{},'observations':{}}
idx=j(d/'联合证据索引.json')
routes=j(d/'归档路径映射.json')
assert len(idx)==len(set(routes.values()))==423 and routes.keys()==idx.keys()
for n,v in idx.items():
    assert meta(Path(n))==v['actual'] and v['expected'] in (None,v['actual'],v['actual']['sha256']),n
deps=j(t/'F1双后端格力交接_依赖指纹.json')
assert len(deps)==346
for n,v in deps.items():
    assert meta(f/n)==idx[str(f/n)]['actual']=={x:v[x] for x in ('bytes','sha256')}
for p in [t/'送审指纹.json',t/'A-B-C技术补充_交付指纹.json']:
    for n,v in j(p).items():assert meta(t/n)==v
state=j(a/'A包验收与放行状态.json')
joint=j(d/'联合封账结果.json')
assert joint['physical_key']==key and joint['total']==12530 and joint['remaining']==11470
for label,p in zip('ABCD',[a,b,c,d]):
    manifest=p/(label+'包交付指纹.json')
    for n,v in j(manifest).items():assert meta(p/n)==v
    tape=list(map(json.loads,rd(p/(label+'包持久流水.jsonl')).splitlines()))
    ticks=[x['monotonic_ns'] for x in tape]
    assert ticks==sorted(ticks)
    zp=next(t.glob('A包_*.zip' if label=='A' else 'F1_'+label+'包*.zip'))
    out=audit['packages'][label]=dict(entries=len(j(manifest)),manifest=sha(manifest),zip=meta(zp),tape=len(tape),
        span_s=(ticks[-1]-ticks[0])/1e9,ops=[v.get('operation',v.get('event')) for v in tape])
    with zipfile.ZipFile(zp) as z:
        names=z.namelist()
        out['zip_entries']=len(names)
        assert len(set(names))==len(names)
        if label=='D':
            table=json.loads(z.read('manifest.json'))
            assert set(table)==set(names)-{'manifest.json'}
            inv={r:Path(src) for src,r in routes.items()}
            for n,v in table.items():
                q=inv.get(n,t/n)
                assert meta(q)==v and z.read(n)==q.read_bytes()
        else:
            mapping={} if label=='A' else json.loads(z.read('input_paths.json'))
            for n in names:
                if n!='input_paths.json':assert z.read(n)==Path(mapping.get(n,p/Path(n).name)).read_bytes()
    if label in 'BC':
        h='C' if p==b else 'D'
        ip=p/(label+'包输入指纹.json')
        inp=j(ip)
        assert tape[0]['code']==inp['code'] and sha(ip)==tape[1]['index']
        for n,v in inp['code'].items():assert meta(p/n)==v
        for n,v in inp['inputs'].items():assert meta(Path(n))==v['actual'] and v['expected'] in [None,v['actual'],v['actual']['sha256']]
        out['inputs']=len(inp['inputs'])
        out['modules']=len(inp['modules'])
        out['module_diffs']=[Path(n).name for n,v in inp['modules'].items() if not Path(n).is_file() or meta(Path(n))!=v]
        assert [r['n'] for r in tape if r['operation'].startswith('reserve_')]==[1]*3
        assert [r['label'] for r in tape if 'label' in r]==list('ZPH')
        for i,name in [(3,h+'_完整参数线段.npz'),(5,h+'_中点格力.npy'),(-1,label+'包验收结果.json')]:
            assert tape[i]['sha256']==sha(p/name)
    if label!='A':assert all(v[x]==0 for v in tape for x in ('LP','root','pose','correction'))
    if label=='D':
        assert all(v[x]==0 for v in tape for x in ('segment','snapshot','review'))
        assert tape[0]['auth']==sha(next(d.glob('*放行*'))) and tape[-1]['report']==sha(next(d.glob('*封账报告.md')))
        assert tape[-2]['summary_sha256']==sha(d/'联合封账结果.json')
mass=j(f/'F1同姿质量与支承接口原量.json')
parts=mass['mass']['parts']
assert mass['pose_key']==key and mass['fixed_wheel_gap_lower_m']>0
close(sum(v['m'] for v in parts),15)
close(sum(v['m']*np.array(v['r']) for v in parts)/15,mass['mass']['cg'])
assert sha(b/'ports.py')==sha(c/'ports.py')

eps=Q(1,2**52)
tol=Q('1e-7')
def check_tables(p,h,tag,M,x,g):
    # Sparse products as exact sums of dyadic numbers. The CSV values are outward binary64.
    tab=rows(p/(tag+'_work.csv'))
    assert len(tab)==11553
    for i,r in enumerate(tab):
        sl=slice(*M['ub_rows'][i:i+2])
        cols=M['ub_columns'][sl]
        coef=M['ub_values'][sl]
        rhs=Q(float(M['u'][i]))
        terms=[(Q(float(v)),x[k],g[k]) for k,v in zip(cols,coef) if v and (x[k] or g[k])]
        nominal=sum(v*z for v,z,_ in terms)-rhs
        noise=sum(abs(v)*u for v,_,u in terms)
        size=sum(abs(v*z) for v,z,_ in terms)+abs(rhs)
        guard=noise+(64*eps*(size+noise) if h=='C' else 32*eps*size)
        if i==11541 and tag=='Z':
            audit[h+'_Z_guard_comparison']={'guard32':up(noise+32*eps*size),'guard64':up(noise+64*eps*(size+noise)),
                'actual':float(r['guard_hi']),'excess32':up(nominal+noise+32*eps*size),'excess64':up(nominal+noise+64*eps*(size+noise))}
        upper=nominal+guard
        assert upper<=tol and int(r['index0'])==i
        assert list(map(float,list(r.values())[2:]))==[float(nominal),up(guard),up(upper),dn(tol-upper)],(h,tag,i)
    bounds=rows(p/(tag+'_bounds.csv'))
    assert len(bounds)==4321
    for i,r in enumerate(bounds):
        lo,hi=M['lower'][i],M['upper'][i]
        guard=g[i]+32*eps*(abs(x[i])+(g[i] if h=='C' else 0))
        same(list(map(float,list(r.values())[:6])),[i,float(x[i]),float(g[i]),up(guard),lo,hi])
        for side,l,sg in [('lower',lo,-1),('upper',hi,1)]:
            if math.isfinite(l):
                exc=sg*(x[i]-Q(float(l)))+guard
                assert exc<=tol and float(r[side+'_excess_hi'])==up(exc) and float(r[side+'_headroom_lo'])==dn(tol-exc)
            else:assert r[side+'_excess_hi']==r[side+'_headroom_lo']==''
    return {str(i):float(tab[i]['excess_hi']) for i in [11541,11552]} | {
        str(i)+side:float(bounds[i][side+'_excess_hi']) for i,side in [(14,'upper'),(77,'upper'),(4320,'lower')]}
def contact(p,tag,M,x,g,rec):
    tab=rows(p/(tag+'_contact.csv'))
    assert len(tab)==1440
    # Independent lower bound for the exact octagon. Diagonals use rounded-up |1/sqrt(2)|.
    beta=Q('0.4157457896300789')
    assert (4*(beta/Q('.45'))**2-2)**2<2
    diag=Q('0.7071067811865476')
    assert 2*diag**2>1
    for i,r in enumerate(tab):
        assert int(r['grid0'])==i and float(r['area_m2'])==M['area'][i]
        a,y,z=x[3*i:3*i+3]
        ea,ey,ez=g[3*i:3*i+3]
        l=z-ez
        cap=80000*Q(float(M['area'][i]))
        assert 0<=float(r['normal_lo'])<=l and 0<=float(r['pressure_margin_lo_N'])<=cap-z-ez
        assert 80>=float(r['pressure_hi_kPa'])>=(80*(z+ez)/cap if cap else 0)
        X,Y=abs(a)+ea,abs(y)+ey
        assert max(X,Y,(X+Y)*diag)<=beta*l
        assert all(float(r['friction_slack_lo_N_'+str(i)])>=0 for i in range(8))
    for side,w in enumerate(rec['feet']):
        ids=range(720*side,720*(side+1))
        force=sum(x[3*i+2] for i in ids)
        err=sum(g[3*i+2] for i in ids)
        err+=32*eps*(force+err)
        same(w['normal_N'],[dn(force-err),up(force+err)])
        assert (side and tag=='Z' and force==err==0 and w['cop_mm'] is None) or force>err
        if side:assert force+err<=1
        for k,(axis,sg,edge) in enumerate([(0,-1,'.025'),(0,1,'-.145'),(1,-1,'.045'),(1,1,'-.045')]):
            slack=Q(0)
            for i in ids:
                l=3*i+2
                arm=sg*(Q(float(M['local'][i,axis]))-Q(edge))
                slack+=arm*x[l]-abs(arm)*(g[l]+32*eps*(x[l]+g[l]))-Q('2e-12')*(x[l]+g[l])
            assert slack>=0 and dn(slack)==w['weighted_slack_Nm_lo'][k]
def balance(H,M,x,g,rec):
    sz=sum(map(abs,x[:-1]))+sum(g[:-1])
    W=np.array(mass['mass']['weight_world_origin'])
    def interval(row,rhs,extra):
        row=list(map(float,row))
        v=dot(row,x)-Q(float(rhs))
        err=dot(map(abs,row),g)
        return v,err+64*eps*(dot(map(abs,row),map(abs,x))+err+abs(Q(float(rhs))))+extra
    for name,rr in rec['balance'].items():
        for i,r in enumerate(rr):
            if name=='world':
                co=np.zeros((1440,3))
                if i<3:co[:,i]=1
                else:
                    co[:,(i+2)%3]=M['world'][:,(i+1)%3]
                    co[:,(i+1)%3]=-M['world'][:,(i+2)%3]
                y,bound=np.r_[co.ravel(),0.],-W[i]
            else:y,bound=M['eq'][i],M['b'][i]
            v,er=interval(y,bound,Q('4e-13') if i<3 else Q('9.81e-11')+Q('4e-12')*sz)
            assert up(abs(v)+er)==r['abs_hi']<=(1e-5 if i<3 else 1e-6)
    for i,r in enumerate(rec['axes']):
        v,er=interval(np.r_[H['motor_map'][i],0.],-H['gravity'][i],Q('2e-11')*sz+Q('2e-9'))
        assert float(-v)==r['tau'] and [dn(-v-er),up(-v+er)]==r['interval']
        assert dn(min(Q(str(H['caps'][i])),Q(float(H['caps'][i])))-abs(v)-er)==r['margin_lo']>=0

def mechanics(H,P,Z):
    for n in ['eq','b','u','ub_rows','ub_columns','ub_values','side','local','world','area']:
        same(Z[n],P[n][:len(Z[n])])
    for i,jj in zip(['side','local','world','area','b'],['sides','local','points','area','b']):same(P[i],H[jj])
    same(P['eq'],np.column_stack([H['Aeq'],np.zeros(6)]))
    same(H['caps'],[11.16]*8+[10]*4)
    same(P['side'],np.repeat([0,1],720))
    same(P['ub_shape'],[11553,4321])
    same(Z['ub_shape'],[11552,4321])
    same(P['ub_columns'][-720:],np.arange(2162,4320,3))
    assert np.all(P['ub_values'][-720:]==1) and P['u'][-1]==.99999998
    assert np.all(P['u'][:11528]==0)
    for i in range(1440):
        ix,iy=divmod(i%720,20)
        cut=ix<4 and 7<=iy<=12
        area=0 if cut else 20 if ix<4 and iy in (6,13) else 25
        close(P['area'][i],area/1e6,1e-16)
        close(P['local'][i],[(ix*5-147.5)/1000,((iy*5-47.5)+((.5 if iy==13 else -.5) if area==20 else 0))/1000,-.05])
        for m in [Z,P]:
            if cut or (m is Z and i>=720):
                assert not np.any(m['lower'][3*i:3*i+3]) and not np.any(m['upper'][3*i:3*i+3])
            else:
                same(m['lower'][3*i:3*i+3],[-math.inf,-math.inf,0])
                same(m['upper'][3*i:3*i+3],[math.inf,math.inf,80000*m['area'][i]*(1-2e-5)])
    assert P['lower'][-1]==Z['lower'][-1]==2e-7 and P['upper'][-1]==Z['upper'][-1]==1
    assert np.all(abs(P['world'][:,2])<1e-10)
    for i in range(11553):
        start,end=P['ub_rows'][i:i+2]
        cols=P['ub_columns'][start:end]
        v=P['ub_values'][start:end]
        if i<11520:
            cell,k=divmod(i,8)
            block=np.zeros(3)
            assert all(0<=q-3*cell<3 for q in cols) and len(set(cols))==len(cols)
            block[cols-3*cell]=v
            close(block,[math.cos(k*math.pi/4),math.sin(k*math.pi/4),-.45*math.cos(math.pi/8)*(1-5e-5)],1e-15)
        else:
            row=np.zeros(4321)
            assert len(set(cols))==len(cols)
            row[cols]=v
            if i<11528:
                foot,k=divmod(i-11520,4)
                target=np.zeros(4321)
                n=slice(720*foot,720*(foot+1))
                target[2160*foot+2:2160*(foot+1):3]=(-1)**k*(P['local'][n,k//2]-[.025,-.145,.045,-.045][k])+2e-8
                same(row,target)
            elif i<11552:
                sign,k=divmod(i-11528,12)
                same(row,np.r_[(-1)**sign*H['motor_map'][k],H['caps'][k]])
                assert P['u'][i]==H['caps'][k]-(-1)**sign*H['gravity'][k]
            else:assert len(cols)==720

def audit_ports(rec,P,v,geom):
    # Nominal cross-check in binary64. Derive rod forces directly from passive
    # moments of detached parts, without Jacobians or the archived coefficient map.
    result=[]
    for s,foot in enumerate(mass['feet']):
        rr=rec['feet'][s]
        ports=rr['ports']
        R=np.array(foot['R'])
        close(R.T@R,np.eye(3))
        G=foot['g']
        U,V,O,F=map(np.array,[foot['k']['c_m'],foot['k']['p_m'],G['o'],G['F']])
        ids=slice(s*720,(s+1)*720)
        loads=v[:-1].reshape(-1,3)[ids]
        joint=np.r_[loads.sum(0),np.cross(P['world'][ids]-foot['E'],loads).sum(0)]
        wrench=np.r_[R.T@joint[:3],R.T@joint[3:]]
        down=R.T@np.array([0,0,-9.81])
        parts=foot['new_parts']
        def weight(ps,at=0):
            return sum((np.r_[q['m']*down,np.cross(np.array(q['local'])-at,q['m']*down)] for q in ps),np.zeros(6))
        def on(host):return [q for q in parts if q['host']==host]
        def by(X):return np.array([q['m']*down for q in on(X)])
        half=by('长杆')/2
        fixed=[q for q in on('CPE') if q['name'][2:] in ('支承桥','夹具','驱动1','驱动2')]
        assert len(fixed)==4
        q=foot['q'][0]
        r=np.array([math.cos(q),0,math.sin(q)])
        shift=.014*np.array([-math.sin(q),0,math.cos(q)])
        n=(V-U)/np.linalg.norm(V-U,axis=1)[:,None]
        A,B=np.cross(V,n)[:,1]
        C,D=np.cross(V-shift,n)@r
        E0=wrench+weight(on('I')+on('S'))+np.r_[half.sum(0),np.cross(V,half).sum(0)]
        roll=E0-weight(on('I'))
        y=-E0[4]
        z=-r@(roll[3:]-np.cross(shift,roll[:3]))
        det=A*D-C*B
        ell=np.array([D*y-B*z,A*z-C*y])/det
        gm=geom['LR'[s]]
        assert gm['det_m2'][0]<det*(1-2*s)<gm['det_m2'][1]<0
        assert gm['sigma_min_lower_m']>.01795
        assert min(abs(t) for row in gm['crank_m'] for t in row)>.00989 and all(l*u>0 for l,u in gm['crank_m'])
        u=half-n*ell[:,None]
        w=half+n*ell[:,None]
        Fo=u+by('曲柄')
        Mo=np.cross(U-O,u+by('曲柄')/2)
        WF=weight(fixed,F)+np.r_[Fo.sum(0),(Mo+np.cross(O-F,Fo)).sum(0)]
        WE=wrench+weight(on('I')+on('S'))+np.r_[w.sum(0),np.cross(V,w).sum(0)]
        roll=WE-weight(on('I'))
        roll[3:]-=np.cross(shift,roll[:3])
        net=WE+WF+np.r_[np.zeros(3),np.cross(F,WF[:3])]+weight([q for q in on('CPE') if q not in fixed])-wrench-weight(parts)
        delta=[]
        def compare(name,value):
            lo,hi=np.array(ports[name]).T
            delta.append(float(max(0,np.max(lo-value),np.max(value-hi))))
        compare('F_on_CPE',WF)
        compare('E_on_CPE',WE)
        compare('roll_S_on_I',roll)
        compare('rod_pressure_N',ell)
        compare('yaw_on_CPE_Nm',np.dot(R.T@foot['yaw_axis_world'],WE[3:]))
        tau=[]
        closure=[]
        for i,ax in enumerate(np.array(G['physical_outward'])):
            compare('rod_force_on_rod_U'+str(i),-u[i])
            compare('rod_force_on_rod_V'+str(i),-w[i])
            compare('O_on_support'+str(i),np.r_[Fo[i],Mo[i]])
            name='support_'+str(i)+'_'
            axial=ax@Fo[i]
            hold=-(ax@Mo[i])*ax
            tau.append(ax@hold)
            far=np.cross(ax,Mo[i]-.012*np.cross(ax,Fo[i]))/.018
            near=-Fo[i]-far
            for k0,w0 in [('near',near),('far',far),('axial_N',axial),('output_holding_Nm',hold),('near_radial_N',np.linalg.norm(near+axial*ax))]:compare(name+k0,w0)
            closure.extend(Mo[i]+np.cross(ax,.012*near+.030*far)+hold)
        compare('tau',tau)
        axis=max(abs(tau[i]-rec['axes'][8+2*s+i]['tau']) for i in range(2))
        residual=max(abs(np.r_[net[3:],WE[4],r@roll[3:],closure]))
        assert max(delta)<1e-9 and residual<1e-6 and max(abs(net[:3]))<1e-5 and axis<1e-6,(delta,axis,residual)
        # Re-propagate the exported outward coefficient boxes with exact rational
        # endpoints. Losing dependencies here is safe for an upper bound.
        inputs=[[1,1]]+rr['wrench_world_at_E']
        boxes={}
        for name,group in gm['coefficients_1_Fxyz_Mxyz'].items():
            boxes[name]=[]
            for row in group:
                assert len(row)==len(inputs)==7
                products=[[Q(a)*Q(b) for a in pair for b in bounds] for pair,bounds in zip(row,inputs)]
                boxes[name].append((sum(map(min,products)),sum(map(max,products))))
        for name,group in boxes.items():
            for (lo,hi),pair in zip(group,ports[name],strict=True):
                assert hi>=pair[0] and lo<=pair[1]
        boxes['res_axis']=[(a-jj,b-ii) for (a,b),(ii,jj) in zip(boxes['tau'],[list(map(Q,rec['axes'][8+2*s+i]['interval'])) for i in range(2)])]
        for name,(_,lim) in rr['residual_upper_and_tolerance'].items():
            assert max(abs(t) for row in boxes[name] for t in row)<=Q(str(lim))
        assert max(abs(t) for row in boxes['tau'] for t in row)<10
        result.append(dict(box_axis_diff_hi_Nm=up(max(abs(t) for row in boxes['res_axis'] for t in row)),
            max_distance_to_box_mixed_units=max(delta),axis_delta_Nm=axis,
            moment_residual_Nm=residual,closure_force_N=max(abs(net[:3])),near1_hi_N=ports['support_0_near_radial_N'][0][1]))
    return result
for h,p in [('C',b),('D',c)]:
    group=state['backends'][h]
    H=npz(f/(h+'_同姿冻结力学矩阵.npz'))
    same(H['origin'],mass['mass']['cg'] if h=='C' else np.zeros(3))
    seg=npz(p/(h+'_完整参数线段.npz'))
    assert str(seg['key'])==key and not seg['wheel'].any()
    z,pp=group['zero'],group['positive']
    Z,P=[npz(f/v['matrix']) for v in [z,pp]]
    mechanics(H,P,Z)
    for n in ('local','world','side','area'):same(seg[n],P[n])
    W=np.array(mass['mass']['weight_world_origin'])
    close(W,np.r_[0,0,-147.15,np.cross(mass['mass']['cg'],[0,0,-147.15])])
    W[3:]-=np.cross(H['origin'],W[:3])
    close(P['b'],-W)
    for i in range(3):
        arms=P['world']-H['origin']
        close(P['eq'][:3,i:4320:3].T,np.tile(np.eye(3)[i],(1440,1)))
        close(P['eq'][3:,i:4320:3].T,np.cross(arms,np.eye(3)[i]))
    close(P['world'],P['local']+np.array(mass['footprints'])[P['side'].astype(int)],1e-10)
    for tag,ref in [('Z',z),('P',pp)]:
        for n in ('matrix','bill','vector','result'):assert sha(f/ref[n])==ref[n+'_sha256']
        vec=j(f/ref['vector'])
        same(seg[tag],vec[ref['vector_field']])
        same(seg['e'+tag],vec[ref['error_field']])
        if h=='C' and tag=='P':
            prior=j(f/'C-P双足法向化简单次替代实案/替代C-P_补正向量与误差.json')
            assert vec['ratio']==.4 and vec['generation_count']==1
            for zz,yy,ee,gg,val,er in zip(seg['Z'],prior['full_4321'],seg['eZ'],prior['component_guard'],seg['P'],seg['eP']):
                assert abs(3*Q(float(zz))+2*Q(yy)-5*Q(float(val)))+3*Q(float(ee))+2*Q(gg)<=5*Q(float(er))
        else:
            if h=='C':raw=j(f/'C-Z法向化简单次替代LP/C-Z替代_原格序未校正向量.json')['full_4321']
            elif tag=='Z':raw=j(f/'D-Z关闭回交单次替代实案/替代D-Z_求解原量_恢复前缀.json')['SciPy_return_prefix']['x']
            else:raw=j(f/'D-P原预留槽独立正载/D-P_求解原量.json')['x']
            cols=vec['correction']['columns']
            assert cols==([62,230,1241] if h=='C' else [0,1,2,3,5,62])
            mask=np.ones(4321,bool)
            mask[cols]=False
            same(np.array(raw)[mask],seg[tag][mask])
            assert not np.any(seg['e'+tag][mask])
            same(seg['e'+tag][cols],vec['correction']['correction_component_bound_N'])
    assert not any(np.any(seg[n][2160:4320]) for n in ('Z','eZ'))
    mid=np.load(p/(h+'_中点格力.npy'),allow_pickle=False)
    err=npz(p/(h+'_中点误差.npz'))
    for i,v in enumerate(mid):
        exact=(Q(float(seg['Z'][i]))+Q(float(seg['P'][i])))/2
        rho=abs(exact-Q(float(v)))
        assert float(exact)==v and Q(str(err['exact_rho'][i]))==rho and err['rho_upper'][i]==up(rho)
        assert err['eH'][i]==up(rho+(Q(float(seg['eZ'][i]))+Q(float(seg['eP'][i])))/2)
    res=j(next(p.glob('*验收结果.json')))
    geom=j(next(p.glob('*接口仿射*.json')))
    coverage=joint['coverage'][h]
    for tag in 'ZPH':
        rec=j(p/(h+'_'+tag+'_验收.json'))
        if tag=='P':
            lo,hi=coverage['right_public_interval']
            assert 0<lo<=rec['feet'][1]['normal_N'][0]<=rec['feet'][1]['normal_N'][1]<=hi<1
        assert rec==res['records'][tag]
        v,g=(mid,err['eH']) if tag=='H' else (seg[tag],seg['e'+tag])
        assert len(v)==len(g)==4321 and min(g)>=0
        mask=(P['lower']==0)&(P['upper']==0)
        assert mask.sum()==144 and not np.any(v[mask]) and not np.any(g[mask])
        x,er=[list(map(Q,map(float,ar))) for ar in [v,g]]
        obs=audit['observations'][h+tag]=check_tables(p,h,tag,P,x,er)
        if h=='D' and tag!='H':
            # Bound consistency only. Transpose gain via exact row elimination on the stored block.
            correction=j(f/group['zero' if tag=='Z' else 'positive']['vector'])['correction']
            ix=correction['columns']
            block=[list(map(Q,map(float,row[ix])))+[Q(i==k) for k in range(6)] for i,row in enumerate(P['eq'])]
            for i in range(6):
                pivot=next(k for k in range(i,6) if block[k][i])
                block[i],block[pivot]=block[pivot],block[i]
                block[i]=[y/block[i][i] for y in block[i]]
                for k in range(6):
                    if i!=k:block[k]=[u-block[k][i]*w for u,w in zip(block[k],block[i])]
            rhs=list(map(Q,correction['source_and_roundoff_rhs_bound']))
            diff=[er[col]-sum(abs(a)*w for a,w in zip(block[i][6:],rhs)) for i,col in enumerate(ix)]
            obs['min_band_minus_exact_gain_N']=float(min(diff))
            source=j(t/'A_B只读原量及接口几何.json')['D_'+tag]
            assert float(Q(source['conservative_excess']['exact']))<=obs['11541']
            assert abs(sum(source['per_group_row_force_guard'].values())-sum(abs(Q(float(H['motor_map'][1,m])))*er[m] for m in ix))<1e-20
        balance(H,P,x,er,rec)
        contact(p,tag,P,x,er,rec)
        obs.update(ports=audit_ports(rec,P,v,geom),right=rec['feet'][1]['normal_N'],left=rec['feet'][0]['normal_N'],
            peak=max(i['peak_kPa_hi'] for i in rec['feet']),max_balance={n:[max(r['abs_hi'] for r in rr[s:s+3]) for s in (0,3)] for n,rr in rec['balance'].items()},
            axis=min((r['margin_lo'],r['name']) for r in rec['axes']),crank=min((r['margin_lo'],r['name']) for r in rec['axes'][8:]),
            max_interface=max(pair[0] for foot in rec['feet'] for pair in foot['residual_upper_and_tolerance'].values()))
        assert all(hi<=lim for foot in rec['feet'] for hi,lim in foot['residual_upper_and_tolerance'].values())
        for n in ['right','left']:assert coverage['ZPH'][tag][n]==obs[n]
        assert coverage['ZPH'][tag]['work']==rec['work']
    assert len(rows(d/'十二轴同单位对照.csv'))==12
    for i,r in enumerate(rows(d/'十二轴同单位对照.csv')):
        lo,tag=min((res['records'][z]['axes'][i]['margin_lo'],z) for z in 'ZP')
        assert float(r[h+'_margin_lower_Nm'])==lo and r[h+'_endpoint']==tag
        for z in 'ZP':assert float(r[h+'_'+z+'_Nm'])==res['records'][z]['axes'][i]['tau']
    for n,rod in res['rods'].items():
        if 'zero_transition_lambda' in rod:
            zeros=[Q(l)/(Q(l)-Q(r)) for l in rod['Z'] for r in rod['P']]
            same([dn(min(zeros)),up(max(zeros))],rod['zero_transition_lambda'])
print(json.dumps(audit,indent=2,ensure_ascii=False))
