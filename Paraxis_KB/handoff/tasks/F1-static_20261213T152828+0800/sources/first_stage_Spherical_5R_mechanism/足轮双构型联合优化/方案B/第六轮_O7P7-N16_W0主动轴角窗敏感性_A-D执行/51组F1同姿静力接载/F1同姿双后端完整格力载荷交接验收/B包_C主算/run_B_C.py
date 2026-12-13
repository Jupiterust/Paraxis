"""JP B-only release. One exact parametric C segment, one check, one dyadic snapshot."""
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
log=B/'B包持久流水.jsonl'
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
             package='B',backend='C',physical_key=KEY,LP=0,root=0,pose=0,correction=0,**kw)
    with log.open('a',encoding='utf8') as f:
        f.write(json.dumps(rec,ensure_ascii=False,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
    if json.loads(log.read_bytes().splitlines()[-1])!=rec:raise IOError('ledger')
def check(v,why):
    if not v:raise ValueError(why)
def bind():
    read(next(P.glob('Paraxis*正式*md')),'3BA0BD59855FB6FA89B84DA19E0E0AE0ADB0D87C172CBCF57056C18F8092C48C')
    release=read(P/'分析Agent1_A包放行补充记录_v1.0.md','E799863B83E1E39742DD85FD4AABF06CF76CA6668AF0AC0EA6BE3731928D2E1F').decode('utf8')
    check('数学 Agent 可在本次直接授权范围内进入 B 包' in release,'release')
    read(next(P.glob('分析Agent1*独立审核意见*md')))
    read(next(P.glob('F1任务书*md')),'B14170EF484F658F9CA12623700E582CE288AAB26CC652884B5D01780B5846AB')
    marks=json.loads(read(A/'A包交付指纹.json','CA2C4088B181CCAA9AB01F315F600762DD24596A9EB429F20C70B54A68BBC172'))
    st=json.loads(read(A/'A包验收与放行状态.json',marks['A包验收与放行状态.json']))
    idx=json.loads(read(A/'A包原件指纹复核.json',marks['A包原件指纹复核.json']))
    bc=st['backends']['C']
    check(st['physical_key']==KEY and bc['technical_binding_pass'] and st['synthetic_pass'] and st['cumulative']==12530,'A')
    def get(n,h=None):
        exp=idx[str(Path(n))]['expected']
        if h:check(h==exp['sha256'],n)
        return read(R/n,exp)
    for src in ('static_lp.py','C-P固定比例0p4单次定姿回验/verify_04.py','C-P零LP载荷转移比例诊断/port_affine.py',
                next(k for k in idx if k.endswith('\\n16_model.py'))):
        get(src)
    mass=json.loads(get('F1同姿质量与支承接口原量.json'))
    check(mass['pose_key']==KEY and mass['mass']['mass_kg']==15 and all(f['distal_n16_package_kg']==.65 for f in mass['feet'])
          and mass['fixed_wheel_gap_lower_m']>0,'mass/pose')
    def npz(b):
        with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in z.files}
    m=npz(get('C_同姿冻结力学矩阵.npz',bc['structure']['frozen_matrix_sha256']))
    cases=[]; matrices=[]; archives=[]
    for k in ('zero','positive'):
        t=bc[k]; data={a:get(t[a],t[a+'_sha256']) for a in ('vector','result','matrix','bill')}
        v=json.loads(data['vector']);a=json.loads(data['result']);matrices.append(npz(data['matrix']))
        check(v['physical_key']==a['physical_key']==KEY and a['passed'] and not a['issues'] and
              a['vector_sha256']==t['vector_sha256'] and not np.any(a['wheel_forces_N']) and
              a['axis_names']==mass['twelve_axis_labels'],'endpoint '+k)
        if k=='zero':
            check(v['correction']['columns']==[62,230,1241],'original basis')
        else: check(v['ratio']==.4 and v['endpoint_C_Z_sha256']==bc['zero']['vector_sha256'],'P provenance')
        x,e=[np.array(v[t[n]],float) for n in ('vector_field','error_field')]
        check(x.shape==e.shape==(4321,) and np.isfinite(x).all() and np.isfinite(e).all() and min(e)>=0,'data')
        check(not np.any(x[:-1].reshape(-1,3)[:,:2]) and not np.any(e[:-1].reshape(-1,3)[:,:2]),'zero tangent specialization')
        cases.append((x,e));archives.append(a)
    z,p=matrices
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
            raw,g=bound(dotterms(zip(p['ub_columns'][a:b],p['ub_values'][a:b]),x,e),q(v))
            t=raw+g; group='friction' if k<11520 else 'CoP' if k<11528 else 'torque' if k<11552 else 'query'
            w.writerow([k,group,float(raw),up(g),up(t),down(limit-t)])
            check(t<=limit,(tag,'row',k,float(t)))
            if t>worst[0]:worst=t,k
    with (B/(tag+'_bounds.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['col0','x','e','guard_hi','lo','hi','lower_excess_hi','upper_excess_hi','lower_headroom_lo','upper_headroom_lo'])
        for k,(v,er,l,h) in enumerate(zip(x,e,p['lower'],p['upper'])):
            g=er+32*u*(abs(v)+er)
            lo=q(l)-v+g if math.isfinite(l) else None
            hi=v-q(h)+g if math.isfinite(h) else None
            w.writerow([k,float(v),up(er),up(g),l,h,*[up(b) if b!=None else '' for b in (lo,hi)],
                        *[down(limit-b) if b!=None else '' for b in (lo,hi)]])
            for s,b in [('lower',lo),('upper',hi)]:
                if b is None:continue
                check(b<=limit,(tag,'bound',k,s,float(b)))
                if b>side[0]:side=b,k,s
            if k in (14,77):
                watch[str(k)]=dict(value_N=float(v),upper_N=h,guard_N=up(g),excess_hi_N=up(hi),headroom_lo_N=down(limit-hi))
    return dict(row0=int(worst[1]),row_excess_hi=up(worst[0]),row_headroom_lo=down(limit-worst[0]),
                col0=int(side[1]),edge=side[2],col_excess_hi=up(side[0]),col_headroom_lo=down(limit-side[0]),watch=watch)

def physics(m,p,mass,x,e,tag):
    sz=sum(map(abs,x[:-1]))+sum(e[:-1])
    base=[Q(4,10**13)]*3+[Q(981,10**13)+2*pt*sz]*3
    world=np.vstack((np.broadcast_to(np.eye(3)[:,None,:],(3,1440,3)),
                    np.cross(m['points'][:,None,:],np.eye(3)[None,:,:]).transpose(2,0,1))).reshape(6,4320)
    bal={}
    for frame,H,b in [('CG',p['eq'],p['b']),('world',world,-np.array(mass['mass']['weight_world_origin']))]:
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
    with (B/(tag+'_contact.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['grid0','side','area_m2','normal_lo','pressure_hi_kPa','pressure_margin_lo_N']+
                                   ['friction_slack_lo_N_'+str(i) for i in range(8)])
        for s in (0,1):
            cells=range(s*720,(s+1)*720); peak=Q(0)
            for i in cells:
                z=x[3*i+2];ez=e[3*i+2];a=q(p['area'][i]);L=z-ez-32*u*(abs(z)+ez)
                cap=80000*a; margin=cap-z-ez-32*u*(abs(z)+ez+cap)
                # Tangential components and their errors were individually verified as exact zeros.
                # Downward bound on 0.45 cos(pi/8), common to all 8 facets.
                fr=Q('0.4157457896300789')*L
                check(min(fr,L,margin)>=0,(tag,'contact',i))
                press=(cap-margin)/(1000*a) if a else Q(0)
                peak=max(peak,press)
                w.writerow([i,'LR'[s],float(a),down(L),up(press),down(margin)]+[down(fr)]*8)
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
            E=mass['feet'][s]['E']; wr=[[0.,0.],[0.,0.],sr]
            for j,sign in [(1,1),(0,-1)]:
                arms=[(sign*(q(p['world'][i,j])-q(E[j])),x[3*i+2],e[3*i+2]) for i in cells]
                y=sum(a*z for a,z,g in arms)
                err=sum(abs(a)*(g+64*u*(z+g))+2*pt*(z+g) for a,z,g in arms)
                wr.append(pair(y,err))
            wr.append([0.,0.])
            feet.append(dict(side='LR'[s],normal_N=sr,wrench_world_at_E=wr,peak_kPa_hi=up(peak),cop_mm=cop or None,
                             weighted_slack_Nm_lo=sl,edge_over_5mm_lo=min(geo) if geo else None))
    return dict(balance=bal,axes=axes,feet=feet,t=float(x[-1]),wheel_forces_N=[[0.]*3 for _ in range(4)])

def certify(m,p,mass,archives,raw):
    maps=[];geom={}
    for i,f in enumerate(mass['feet']):
        compiled,geom['LR'[i]]=ports.maps(f,i,archives[0]['N16_part_force_check']['ports_and_ends'][i])
        maps.append(compiled)
    save('C_接口仿射系数与分支.json',geom)
    results={}
    for tag,(v,g) in raw.items():
        x=list(map(q,v));e=list(map(q,g))
        box=work(p,x,e,tag); a=physics(m,p,mass,x,e,tag);a['work']=box
        for i,foot in enumerate(a['feet']):
            vals,res=ports.evaluate(maps[i],foot['wrench_world_at_E'],[t['interval'] for t in a['axes'][8+2*i:10+2*i]])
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
        save('C_'+tag+'_验收.json',a)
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
    return dict(passed=True,backend='C',key=KEY,records=results,segment_axis_margin_lower_Nm=margins,
                controlling_axis=mass['twelve_axis_labels'][margins.index(min(margins))],rods=rods,
                interval_rule='exact real lambda in [0,1]. For signed affine quantities interpolate Z,P lower and upper separately. H is checked separately.',
                strict_zero_columns=144,friction_mu=.45,working_query_upper=.99999998,physical_upper_N=1.,new_LP=0,new_correction=0,
                model='fixed F1, 15 kg, N16 0.65 kg each, C CG plus world origin',total=12530)

def main():
    # Exclusive claim prevents accidental re-entry even after process interruption.
    with log.open('x'):pass
    src={t.name:meta(t.read_bytes()) for t in [Path(__file__),Path(ports.__file__)]}
    event('binding',code=src,authority='JP 现在开始执行B包 / supplemental release; no claim of Agent 2 approval')
    try:
        m,p,mass,cases,archives=bind()
        run=dict(inputs=deps,code=src,python=sys.version,mpmath=ports.mpmath.__version__,numpy=np.__version__,
                 modules={str(path):meta(path.read_bytes()) for path in set(Path(mod.__file__) for mod in list(sys.modules.values())
                        if getattr(mod,'__file__',None) and Path(mod.__file__).is_file())})
        event('bound',index=save('B包输入指纹.json',run))
        (z,ez),(y,ep)=cases
        event('reserve_segment',n=1)
        with (B/'C_完整参数线段.npz').open('xb') as out:
            np.savez_compressed(out,Z=z,P=y,eZ=ez,eP=ep,formula='(1-lambda)*Z+lambda*P; real lambda in [0,1]',
                                key=KEY,world=p['world'],local=p['local'],area=p['area'],side=p['side'],wheel=np.zeros((4,3)))
        event('segment_saved',sha256=sha((B/'C_完整参数线段.npz').read_bytes()))
        event('reserve_snapshot',n=1,lambda_exact='1/2')
        exact=[(q(a)+q(b))/2 for a,b in zip(z,y)]
        h=np.array([float(a) for a in exact])
        with (B/'C_中点格力.npy').open('xb') as out:np.save(out,h,allow_pickle=False)
        h2=np.load(B/'C_中点格力.npy',allow_pickle=False)
        check(np.array_equal(h.view('u8'),h2.view('u8')),'roundtrip')
        rho=[abs(a-q(b)) for a,b in zip(exact,h2)]
        eh=np.array([up((q(a)+q(b))/2+r) for a,b,r in zip(ez,ep,rho)])
        check(not np.any(eh[(p['lower']==0)&(p['upper']==0)]),'snapshot strict zero')
        with (B/'C_中点误差.npz').open('xb') as out:
            np.savez_compressed(out,rho_upper=np.array(list(map(up,rho))),eH=eh,exact_rho=np.array(list(map(str,rho))))
        event('snapshot_saved',rho_max=up(max(rho)),sha256=sha((B/'C_中点格力.npy').read_bytes()))
        event('reserve_review',n=1,scope='P domain Z,P and rounded H, continuous analytical enclosure')
        result=certify(m,p,mass,archives,{'Z':cases[0],'P':cases[1],'H':(h2,eh)})
        event('review_end',passed=True,sha256=save('B包验收结果.json',result))
        print('B OK',result['segment_axis_margin_lower_Nm'])
    except BaseException as exc:
        event('STOP',reason=repr(exc));raise
if __name__=='__main__':main()

