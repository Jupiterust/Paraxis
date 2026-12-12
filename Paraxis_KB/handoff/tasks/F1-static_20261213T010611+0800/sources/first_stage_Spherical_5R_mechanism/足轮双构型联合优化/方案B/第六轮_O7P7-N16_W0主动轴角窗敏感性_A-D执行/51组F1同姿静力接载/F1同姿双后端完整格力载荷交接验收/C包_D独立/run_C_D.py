"""JP C-only release. One exact parametric D segment, one check, one dyadic snapshot."""
import sys,os,hashlib,json,time,io,csv,math,platform
from datetime import datetime,timezone
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import ports
if not __debug__ or sys.flags.optimize:raise RuntimeError('disabled checks')
B=Path(__file__).resolve().parent
P=B.parent;R=P.parent;A=P/'A包_执行前验收'
KEY='A/F1/+16mm/W0/51'
log=B/'C包持久流水.jsonl'
deps={}
def sha(b):return hashlib.sha256(b).hexdigest().upper()
def meta(b):return dict(bytes=len(b),sha256=sha(b))
def read(p,h=None):
    b=p.read_bytes(); d=meta(b)
    if h is not None and h not in (d,d['sha256']):raise ValueError(str(p)+' fingerprint')
    deps[str(p)]=dict(actual=d,expected=h)
    return b
def save(name,data):
    with (B/name).open('x',encoding='utf8') as f:
        json.dump(data,f,ensure_ascii=False,indent=1,allow_nan=False,default=lambda x:x.tolist())
        f.flush();os.fsync(f.fileno())
    return sha((B/name).read_bytes())
def event(op,**kw):
    rec=dict(utc=datetime.now(timezone.utc).isoformat(),monotonic_ns=time.monotonic_ns(),operation=op,
             package='C',backend='D',physical_key=KEY,LP=0,root=0,pose=0,correction=0,**kw)
    with log.open('a',encoding='utf8') as f:
        f.write(json.dumps(rec,ensure_ascii=False,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
    if json.loads(log.read_bytes().splitlines()[-1])!=rec:raise IOError('ledger')
def check(v,why):
    if not v:raise ValueError(why)
def bind():
    read(next(P.glob('Paraxis*正式*md')),'3BA0BD59855FB6FA89B84DA19E0E0AE0ADB0D87C172CBCF57056C18F8092C48C')
    release=read(B/'C包_JP单独放行记录.md','F66B53E241836EA98C5E64B01D902704B021E0CEA79C82F06FC4C1F10C9815BF').decode('utf8')
    check('现在可以继续执行C包，我放行，记录当前仅JP放行，继续执行即可' in release,'release')
    global prior11541
    prior11541=json.loads(read(P/'A_B只读原量及接口几何.json','3E70684821C1F40DC9B28F2750AB889D20EB98B9E690F582D6B433C7B83D0D88'))
    read(P/'D工作行11541原系数.csv','741EC951BD7B717766518FB2BAA4F22FB3E99F1422682EF17331482843AB2DF8')
    read(P/'复核A_B原量.py','0F58E090FDD85A12F06F91ACBE1B290860F646E9D47554D67A94EF46B715331F')
    read(B/'ports.py','5693A7A22BCF1368CA0BF4A5870708B431402C3CE3B0CA080BC98EF1E21013A6')
    read(next(P.glob('F1任务书*md')),'B14170EF484F658F9CA12623700E582CE288AAB26CC652884B5D01780B5846AB')
    marks=json.loads(read(A/'A包交付指纹.json','CA2C4088B181CCAA9AB01F315F600762DD24596A9EB429F20C70B54A68BBC172'))
    st=json.loads(read(A/'A包验收与放行状态.json',marks['A包验收与放行状态.json']))
    idx=json.loads(read(A/'A包原件指纹复核.json',marks['A包原件指纹复核.json']))
    bc=st['backends']['D']
    check(st['physical_key']==KEY and bc['technical_binding_pass'] and st['synthetic_pass'] and st['cumulative']==12530,'A')
    def get(n,h=None):
        exp=idx[str(Path(n))]['expected']
        if h:check(h==exp['sha256'],n)
        return read(R/n,exp)
    for name in idx:
        if name.startswith(('D-Z同键零LP静力回验','D-P同键零LP静力回验','D-P原预留槽独立正载','D-Z原预留槽独立零载','D-Z关闭回交单次替代实案')) or (
             'D-Z零LP归档补正与证据复核' in name and '合成' not in name) or (
             '独立审核意见' in name and ('D-P同键' in name or 'D-Z同键' in name or 'D-Z零LP归档' in name)):
            get(name)
    for name in ['static_lp.py','mechanics.py',next(k for k in idx if k.endswith('n16_model.py'))]:get(name)
    def document(n):return json.loads(get(n))
    orig=document('D-Z原预留槽独立零载/D-Z_求解原量.json')
    check(orig['crossover_iterations']==1186 and orig['iterations']==10,'old failure')
    ev=document('D-Z零LP归档补正与证据复核/原档证据及计数字段裁定.json')
    check(len(ev['archived_raw_fields'])==4 and all(x is None for x in ev['archived_raw_fields'].values()),'null counters')
    check(all(ev['provenance_assessment'][k]['equivalent_run_evidence'] for k in ('zero_crossover','pure_ipm')) and ev['recovered_vector_bitwise_match'],'Z evidence')
    rawZ=document('D-Z关闭回交单次替代实案/替代D-Z_求解原量_恢复前缀.json')['SciPy_return_prefix']
    rawP=document('D-P原预留槽独立正载/D-P_求解原量.json')
    check(rawP['call_id']=='48a640dbe139411e92e36dcb949f1538' and rawP['native_counters']==dict(ipm_nit=13,simplex_nit=0,crossover_nit=0),'P raw')
    check(ev['call_id']==rawZ['call_id']=='27643955d6b2462e88dd8eceb1a643ee','Z raw')
    check(rawP['archived_physical_mechanics_sha256']==bc['structure']['frozen_matrix_sha256'],'D mechanics')
    for entry in get('D-P原预留槽独立正载/D-P_调用流水.jsonl').splitlines():check(json.loads(entry)['id']==rawP['call_id'],'P tape')
    mass=json.loads(get('F1同姿质量与支承接口原量.json'))
    check(mass['pose_key']==KEY and mass['mass']['mass_kg']==15 and all(f['distal_n16_package_kg']==.65 for f in mass['feet'])
          and mass['fixed_wheel_gap_lower_m']>0,'mass/pose')
    def npz(b):
        with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in z.files}
    m=npz(get('D_同姿冻结力学矩阵.npz',bc['structure']['frozen_matrix_sha256']))
    cases=[]; matrices=[]; archives=[]
    for k in ('zero','positive'):
        t=bc[k]; data={a:get(t[a],t[a+'_sha256']) for a in ('vector','result','matrix','bill')}
        v=json.loads(data['vector']);a=json.loads(data['result']);matrices.append(npz(data['matrix']))
        raw=rawZ if k=='zero' else rawP
        bill=json.loads(data['bill'])
        check(bill['physical_key']==a['physical_key']==raw['physical_key']==KEY and a['passed'] and not a['issues']
              and not np.any(a['wheel_forces_N']) and a['axis_names']==mass['twelve_axis_labels'],'endpoint '+k)
        check(bill['passed'] and bill['arithmetic_corrections']==1 and bill['new_LP']==0 and
              v['correction']==a['correction'] and v['correction']['columns']==[0,1,2,3,5,62],'archive correction')
        if k=='zero':
            check(v['archived_call_id']==a['archived_call_id']==raw['call_id']==bill['archived_LP_call_id']
                  and v['input_sha256']==a['original_vector_sha256']==sha(get('D-Z关闭回交单次替代实案/替代D-Z_求解原量_恢复前缀.json'))
                  and v['matrix_sha256']==a['work_matrix_sha256']==t['matrix_sha256'],'Z provenance')
        else:
            check(v['call_id']==a['call_id']==raw['call_id']==bill['original_call_id'] and bill['cumulative']==12530
                  and v['source_raw_sha256']==a['raw_return_sha256']==sha(get('D-P原预留槽独立正载/D-P_求解原量.json'))
                  and v['D_matrix_sha256']==a['D_P_work_matrix_sha256']==t['matrix_sha256']
                  and a['work_constraint_error_sha256']==sha(get('D-P同键零LP静力回验/D-P_全部工作行与边界误差.npz')),'P provenance')
        x,e=[np.array(v[t[n]],float) for n in ('vector_field','error_field')]
        check(x.shape==e.shape==(4321,) and np.isfinite(x).all() and np.isfinite(e).all() and min(e)>=0,'data')
        mask=np.ones(4321,bool);idx6=v['correction']['columns'];mask[idx6]=False
        check(np.array_equal(x[mask].view('u8'),np.array(raw['x'])[mask].view('u8')) and np.all(e[mask]==0)
              and np.array_equal(e[idx6],v['correction']['correction_component_bound_N']),'source error')
        check(np.array_equal(x[:-1],np.ravel(a['foot_grid_force_N'])) and
              np.array_equal(e[:-1],np.ravel(a['component_guard_N'])),'full 3D force order')
        x.flags.writeable=e.flags.writeable=False
        cases.append((x,e));archives.append(a)
    z,p=matrices
    check(not np.any(m["origin"]) and np.array_equal(m["caps"],[11.16]*8+[10.]*4),"origin/capacity")
    eq=np.array_equal
    for k in ['eq','b','world','local','area','side','ub_rows','ub_values','ub_columns','u']:
        check(eq(z[k],p[k][:len(z[k])]),'common '+k)
    for k,h in [('world','points'),('local','local'),('area','area'),('side','sides')]:
        check(eq(p[k],m[h]),'mechanics '+h)
    check(eq(p['eq'][:,:-1],m['Aeq']) and not np.any(p['eq'][:,-1]) and eq(p['b'],m['b']),'balance')
    check(eq(p['ub_shape'],[11553,4321]) and eq(z['ub_shape'],[11552,4321]),'dimensions')
    check(eq(p['side'],np.repeat([0,1],720)) and np.count_nonzero(p['area'][720:])==696,'sides')
    check(eq(p['ub_columns'][-720:],np.arange(2162,4320,3)) and np.all(p['ub_values'][-720:]==1)
          and p['u'][-1]==.99999998 and p['ub_rows'][-2]==len(p['ub_values'])-720,'query')
    fixed=(p['lower']==0)&(p['upper']==0)
    check(fixed.sum()==144 and eq(fixed[:-1],np.repeat(p['area']==0,3)) and
          np.all(p['lower']<=z['lower']) and np.all(z['upper']<=p['upper']),'nested bounds')
    check(all(not np.any(x[fixed]) and not np.any(e[fixed]) for x,e in cases) and
          all(not np.any(x[2160:4320]) for x in cases[0]),'structural zeros')
    for s in (0,1):
        for h in ['U','V','R_comp_to_world','E_world_m','O_comp_m','F_comp_m']:
            check(eq(*[d['N16_part_force_check']['ports_and_ends'][s][h] for d in archives]),h)
    check(eq(p['eq'][:3,2162:4320:3],np.tile([[0.],[0.],[1.]],(1,720))),'ground normal')
    check((p['lower']!=z['lower']).sum()==1392 and (p['upper']!=z['upper']).sum()==2088,'released variables')
    check(eq(p['lower'][-1],2e-7) and p['upper'][-1]==1 and
          np.all(p['area']>=0) and np.count_nonzero(p['area'][:720])==696,'bounds')
    return m,p,mass,cases,archives

def q(x):return Q(float(x))
def up(x):
    y=float(x)
    return math.nextafter(y,math.inf) if q(y)<x else y
def down(x):return -up(-x)
def pair(x,e):return [down(x-e),up(x+e)]
u=Q(1,2**52); limit=Q(1,10**7); pt=Q(2,10**12)
def dotterms(entries,x,e):
    val=Q(0);err=Q(0);size=Q(0)
    for j,a in entries:
        if a and (x[j] or e[j]):
            g=q(a);t=g*x[j];val+=t;err+=abs(g)*e[j];size+=abs(t)
    return val,err,size
def bound(t,b,extra=0):
    y,g,s=t
    return y-b,g+64*u*(s+g+abs(b))+extra
def work(p,x,e,tag):
    worst=(-math.inf,None);side=(-math.inf,None); watch={}
    with (B/(tag+'_work.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['index0','group','nominal','guard_hi','excess_hi','headroom_lo'])
        for k,v in enumerate(p['u']):
            a,b=p['ub_rows'][k:k+2]
            y,eg,mag=dotterms(zip(p['ub_columns'][a:b],p['ub_values'][a:b]),x,e)
            raw=y-q(v); rg=32*u*(mag+abs(q(v)));g=eg+rg
            if k in (11541,11552):
                watch['row_'+str(k)]=dict(nominal=float(raw),exact_nominal=str(raw),vector_guard=up(eg),
                   arithmetic_guard=up(rg),upper=up(raw+g),exact_upper=str(raw+g),headroom=down(limit-raw-g),
                   fsum_check=math.fsum(float(c)*float(x[j]) for c,j in zip(p['ub_values'][a:b],p['ub_columns'][a:b]))-float(v))
                if k==11541 and tag in ('Z','P'):
                    original=prior11541['D_'+tag]
                    check(Q(original['conservative_excess']['exact'])==raw+g,'row11541 exact reconciliation')
                    watch['row_11541']['archived_source_breakdown']=original['per_group_row_force_guard']
                    watch['row_11541']['reconcile']=original['archive_inverse_and_float_reconciliation']

            t=raw+g; group='friction' if k<11520 else 'CoP' if k<11528 else 'torque' if k<11552 else 'query'
            w.writerow([k,group,float(raw),up(g),up(t),down(limit-t)])
            check(t<=limit,(tag,'row',k,float(t)))
            if t>worst[0]:worst=t,k
    with (B/(tag+'_bounds.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['col0','x','e','guard_hi','lo','hi','lower_excess_hi','upper_excess_hi','lower_headroom_lo','upper_headroom_lo'])
        for k,(v,er,l,h) in enumerate(zip(x,e,p['lower'],p['upper'])):
            g=er+32*u*abs(v)
            lo=q(l)-v+g if math.isfinite(l) else None
            hi=v-q(h)+g if math.isfinite(h) else None
            w.writerow([k,float(v),up(er),up(g),l,h,*[up(b) if b!=None else '' for b in (lo,hi)],
                        *[down(limit-b) if b!=None else '' for b in (lo,hi)]])
            for s,b in [('lower',lo),('upper',hi)]:
                if b is None:continue
                check(b<=limit,(tag,'bound',k,s,float(b)))
                if b>side[0]:side=b,k,s
            if k in (14,77,4320):
                watch[str(k)]=dict(value_N=float(v),upper_N=h,guard_N=up(g),excess_hi_N=up(hi),headroom_lo_N=down(limit-hi))
    return dict(row0=int(worst[1]),row_excess_hi=up(worst[0]),row_headroom_lo=down(limit-worst[0]),
                col0=int(side[1]),edge=side[2],col_excess_hi=up(side[0]),col_headroom_lo=down(limit-side[0]),watch=watch)

def physics(m,p,mass,x,e,tag):
    sz=sum(map(abs,x[:-1]))+sum(e[:-1])
    base=[Q(4,10**13)]*3+[Q(981,10**13)+2*pt*sz]*3
    world=np.vstack((np.broadcast_to(np.eye(3)[:,None,:],(3,1440,3)),
                    np.cross(m['points'][:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1))).reshape(6,4320)
    bal={}
    for frame,H,b in [('D_world',p['eq'],p['b']),('world',world,-np.array(mass['mass']['weight_world_origin']))]:
        rows=[]
        for k,row in enumerate(H):
            y,g=bound(dotterms(enumerate(row),x,e),q(b[k]),base[k])
            t=Q(1,10**(5 if k<3 else 6));check(abs(y)+g<=t,(tag,frame,k))
            rows.append(dict(residual=float(y),guard=up(g),abs_hi=up(abs(y)+g),limit=float(t)))
        bal[frame]=rows
    axes=[]
    for j,row in enumerate(m['motor_map']):
        t,g=bound(dotterms(enumerate(row),x,e),-q(m['gravity'][j]),Q(2,10**11)*sz+Q(2,10**9))
        cap=min(q(m['caps'][j]),Q('11.16') if j<8 else Q(10))
        margin=cap-abs(t)-g
        check(margin>=0,(tag,'capacity',j))
        axes.append(dict(name=mass['twelve_axis_labels'][j],tau=float(-t),guard=up(g),interval=pair(-t,g),
                         margin_lo=down(margin),cap=float(cap)))
    feet=[]
    # Use stored coefficients of all eight facets. Enclose ideal directions, too.
    beta=Q('0.4157457896300789')
    dirs=list(zip(map(q,np.cos(np.arange(8)*np.pi/4)),map(q,np.sin(np.arange(8)*np.pi/4))))
    with (B/(tag+'_contact.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['grid0','side','area_m2','normal_lo','pressure_hi_kPa','pressure_margin_lo_N']+
                                   ['friction_slack_lo_N_'+str(i) for i in range(8)])
        for s in (0,1):
            cells=range(s*720,(s+1)*720); peak=Q(0);tight=None;minpress=None;minnormal=None
            for i in cells:
                z=x[3*i+2];ez=e[3*i+2];a=q(p['area'][i]);L=z-ez-32*u*(abs(z)+ez)
                cap=80000*a; margin=cap-z-ez-32*u*(abs(z)+ez+cap)
                fx,fy=x[3*i:3*i+2];ex,ey=e[3*i:3*i+2]
                planes=[]
                for h,(cx,cy) in enumerate(dirs):
                    tang=cx*fx+cy*fy
                    guard=abs(cx)*ex+abs(cy)*ey+32*u*(abs(cx*fx)+abs(cy*fy)+beta*abs(z))
                    guard+=Q('2e-15')*(abs(fx)+abs(fy)+ex+ey)
                    planes.append(beta*(z-ez)-tang-guard)
                check(min(L,margin,*planes)>=0,(tag,'contact',i,float(min(planes)),float(L),float(margin)))
                if a>0 and z>0:
                    tight=min(tight or (math.inf,), (min(planes),i,planes.index(min(planes))))
                    minpress=min(minpress or (math.inf,), (margin,i))
                    minnormal=min(minnormal or (math.inf,), (L,i))
                press=(cap-margin)/(1000*a) if a else Q(0)
                peak=max(peak,press)
                w.writerow([i,'LR'[s],float(a),down(L),up(press),down(margin)]+list(map(down,planes)))
            F=sum(x[3*i+2] for i in cells);G=sum(e[3*i+2] for i in cells)
            Fg=G+32*u*(F+G)
            sr=pair(F,Fg)
            if s==1 and tag=='Z':check(F==G==0,'Z zero')
            else:check(F-Fg>0,(tag,'normal',s))
            if s==1:check(F+Fg<=1,'right load')
            if s==0 and tag=='Z':check(abs(F-Q('147.15'))+Fg<=Q('1e-5'),'Z full')
            cop=[]; sl=[]; geo=[]
            for j,minc,maxc in [(0,Q('-.145'),Q('.025')),(1,Q('-.045'),Q('.045'))]:
                vals=[(q(p['local'][i,j]),x[3*i+2],e[3*i+2]) for i in cells]
                N=sum(a*z for a,z,g in vals)
                Ng=sum(abs(a)*(g+32*u*(z+g))+pt*(z+g) for a,z,g in vals)
                if F:
                    ratios=[1000*t/b for t in (N-Ng,N+Ng) for b in (F-Fg,F+Fg)]
                    cop.append([down(min(ratios)),up(max(ratios))])
                for b,sgn in [(maxc,1),(minc,-1)]:
                    nom=sgn*(b*F-N)
                    g=sum(abs(b-a)*(er+32*u*(z+er))+pt*(z+er) for a,z,er in vals)
                    check(nom>=g,(tag,'weighted CoP',s,j,sgn))
                    sl.append(down(nom-g))
                    if F:geo.append(down(1000*(nom-g)/(F+Fg)))
            # Ground contact wrench on foot, world components referenced to E.
            E=mass['feet'][s]['E'];wr=[];nom=[];errall=[]
            for j in range(3):
                y=sum(x[3*i+j] for i in cells);er=sum(e[3*i+j] for i in cells)
                size=sum(abs(x[3*i+j]) for i in cells)
                err=er+64*u*(size+er)
                wr.append(pair(y,err));nom.append(float(y));errall.append(up(err))
            for j in range(3):
                y=Q(0);err=Q(0)
                for i in cells:
                    for h,l,sign in [((j+1)%3,(j+2)%3,1),((j+2)%3,(j+1)%3,-1)]:
                        arm=sign*(q(p['world'][i,h])-q(E[h]))
                        value=x[3*i+l];er=e[3*i+l]
                        y+=arm*value
                        err+=abs(arm)*(er+64*u*(abs(value)+er))+2*pt*(abs(value)+er)
                wr.append(pair(y,err));nom.append(float(y));errall.append(up(err))
            def closest(t):return [down(t[0]),*t[1:]] if t else None
            feet.append(dict(side='LR'[s],normal_N=sr,wrench_world_at_E=wr,nominal_world_at_E=nom,
                             absolute_error_world_at_E=errall,peak_kPa_hi=up(peak),cop_mm=cop or None,
                             friction_positive_grid_min=closest(tight),normal_positive_grid_min=closest(minnormal),
                             pressure_loaded_grid_slack=closest(minpress),nonzero_tangent_cells=sum(1 for i in cells if x[3*i] or x[3*i+1]),
                             weighted_slack_Nm_lo=sl,edge_over_5mm_lo=min(geo) if geo else None))
    return dict(balance=bal,axes=axes,feet=feet,t=float(x[-1]),wheel_forces_N=[[0.]*3 for _ in range(4)])

def certify(m,p,mass,archives,raw):
    maps=[];geom={}
    for i,f in enumerate(mass['feet']):
        compiled,geom['LR'[i]]=ports.maps(f,i,archives[0]['N16_part_force_check']['ports_and_ends'][i])
        maps.append(compiled)
    save('D_接口仿射系数与分支.json',geom)
    results={}
    for tag,(v,g) in raw.items():
        x=list(map(q,v));e=list(map(q,g))
        box=work(p,x,e,tag); a=physics(m,p,mass,x,e,tag);a['work']=box
        if tag!='H':
            test=archives[int(tag=='P')]
            for rec,out in zip(test['twelve_axis_effort_Nm'],a['axes']):
                check(out['interval'][0]<=rec<=out['interval'][1],(tag,'torque provenance',out['name']))

        for i,foot in enumerate(a['feet']):
            vals,res=ports.evaluate(maps[i],foot['wrench_world_at_E'],[t['interval'] for t in a['axes'][8+2*i:10+2*i]])
            check(all(max(abs(t) for t in pair)<=10 for pair in vals['tau']),(tag,i,'N16 direct'))
            foot.update(ports=vals,residual_upper_and_tolerance=res)
            for k,(upper,tol) in res.items():
                check(upper<=tol,(tag,'interface',i,k,upper,tol))
            if tag!='H':
                archived=archives[int(tag=='P')]['N16_part_force_check']['ports_and_ends'][i]
                def source(name):
                    for prefix in ['rod_force_on_rod_U','rod_force_on_rod_V','O_on_support']:
                        if name.startswith(prefix):return archived[prefix][int(name[-1])]
                    if name.startswith('support_'):
                        _,id,field=name.split('_',2)
                        if field=='near_radial':return None
                        return archived['support'][int(id)][field]
                    return archived[name]
                delta={}
                for k,bounds in vals.items():
                    if k.startswith('res_'):continue
                    value=source(k)
                    if value is None:continue
                    diff=max(max(0,l-z,z-h) for (l,h),z in zip(bounds,np.atleast_1d(value),strict=True))
                    check(diff<1e-9,(tag,'archive',i,k,float(diff)))
                    delta[k]=float(diff)
                foot['archive_distance_outside_interval']=delta
        results[tag]=a
        save('D_'+tag+'_验收.json',a)
        event('review_component',label=tag)
    # Domain is the symbolic segment, not the rounded half-point.
    ends=[results[t] for t in ['Z','P']]
    margins=[min(t['axes'][j]['margin_lo'] for t in ends) for j in range(12)]
    rods={}
    for i in (0,1):
        for j in (0,1):
            a,b=[t['feet'][i]['ports']['rod_pressure_N'][j] for t in ends]
            info=dict(Z=a,P=b,range_N=[min(a[0],b[0]),max(a[1],b[1])])
            if a[0]*b[0]<0 and a[0]*a[1]>0 and b[0]*b[1]>0:
                rr=[q(y)/(q(y)-q(z)) for y in a for z in b]
                info['zero_transition_lambda']=[down(min(rr)),up(max(rr))]
            rods['LR'[i]+str(j+1)]=info
    return dict(passed=True,backend='D',key=KEY,records=results,segment_axis_margin_lower_Nm=margins,
                controlling_axis=mass['twelve_axis_labels'][margins.index(min(margins))],rods=rods,
                interval_rule='exact real lambda in [0,1]. For signed affine quantities interpolate Z,P lower and upper separately. H is checked separately.',
                strict_zero_columns=144,friction_mu=.45,working_query_upper=.99999998,physical_upper_N=1.,new_LP=0,new_correction=0,authorization='JP only; C package; no D package',
                model='fixed F1, 15 kg, N16 0.65 kg each, D world origin and independent world reconstruction',total=12530)

def main():
    # Exclusive claim prevents accidental re-entry even after process interruption.
    with log.open('x'):pass
    src={t.name:meta(t.read_bytes()) for t in [Path(__file__),Path(ports.__file__)]}
    event('binding',code=src,authority='JP only: 现在可以继续执行C包，我放行，记录当前仅JP放行，继续执行即可')
    try:
        m,p,mass,cases,archives=bind()
        run=dict(inputs=deps,code=src,python=sys.version,mpmath=ports.mpmath.__version__,numpy=np.__version__,
                 modules={str(path):meta(path.read_bytes()) for path in set(Path(mod.__file__) for mod in list(sys.modules.values())
                        if getattr(mod,'__file__',None) and Path(mod.__file__).is_file())})
        event('bound',index=save('C包输入指纹.json',run))
        (z,ez),(y,ep)=cases
        event('reserve_segment',n=1)
        with (B/'D_完整参数线段.npz').open('xb') as out:
            np.savez_compressed(out,Z=z,P=y,eZ=ez,eP=ep,formula='(1-lambda)*Z+lambda*P; real lambda in [0,1]',
                                key=KEY,world=p['world'],local=p['local'],area=p['area'],side=p['side'],wheel=np.zeros((4,3)))
        event('segment_saved',sha256=sha((B/'D_完整参数线段.npz').read_bytes()))
        event('reserve_snapshot',n=1,lambda_exact='1/2')
        exact=[(q(a)+q(b))/2 for a,b in zip(z,y)]
        h=np.array([float(a) for a in exact])
        with (B/'D_中点格力.npy').open('xb') as out:np.save(out,h,allow_pickle=False)
        h2=np.load(B/'D_中点格力.npy',allow_pickle=False)
        check(np.array_equal(h.view('u8'),h2.view('u8')),'roundtrip')
        rho=[abs(a-q(b)) for a,b in zip(exact,h2)]
        eh=np.array([up((q(a)+q(b))/2+r) for a,b,r in zip(ez,ep,rho)])
        check(not np.any(eh[(p['lower']==0)&(p['upper']==0)]),'snapshot strict zero')
        with (B/'D_中点误差.npz').open('xb') as out:
            np.savez_compressed(out,rho_upper=np.array(list(map(up,rho))),eH=eh,exact_rho=np.array(list(map(str,rho))))
        event('snapshot_saved',rho_max=up(max(rho)),sha256=sha((B/'D_中点格力.npy').read_bytes()))
        event('reserve_review',n=1,scope='P domain Z,P and rounded H, continuous analytical enclosure')
        result=certify(m,p,mass,archives,{'Z':cases[0],'P':cases[1],'H':(h2,eh)})
        event('review_end',passed=True,sha256=save('C包验收结果.json',result))
        print('C/D independent OK',result['segment_axis_margin_lower_Nm'])
    except BaseException as exc:
        event('STOP',reason=repr(exc));raise
if __name__=='__main__':main()

