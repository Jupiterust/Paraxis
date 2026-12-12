"""Rebuild 413 signed spatial window rows for the three nested domains."""
from bounds_space import *
from wheel_study import *

UNITS={'mm':3e-4,'deg':5e-5,'rad':1e-6,'unit':5e-6,'m2':2e-8,'m4':2e-9,'m/rad':5e-8}

def left_pitch(e,coef):
    mg=e['mg'];q=e['q'];b,R,P,h,_=e['p'];I=mg.I
    w=coef[3:]
    O=[mg.cross(w,[mg.qi(q,i,'O',j)-I(b[j],4e-9) for j in range(3)]) for i in (0,1)]
    v=[coef[0]*I(.001)+O[0][0],O[0][1]-O[1][1],coef[1]*I(.001)+O[0][2]]
    chi=I(h[0],q['proof']['endpoint_chi_source_error_bound']+q['proof']['chi_Taylor_tail_rad']+2e-12)
    c,s=iv.cos(chi),iv.sin(chi)
    ll=mg.dot([mg.qi(q,0,'W',j)-mg.qi(q,0,'O',j) for j in range(3)],[c,s,I(0)])
    xp=(s*v[0]-c*v[1])/ll
    ce=[mg.qi(q,0,'E',j)-mg.qi(q,0,'C',j) for j in range(3)]
    tan=-ce[2]/ce[0]
    T=tan*c
    return ((1+tan*tan)*c*coef[2]-tan*s*xp)/(1+T*T)

def form(e):
    old=e['old']; q=e['q']; p=e['p']; k=e['k']
    M=e['M']; cols=np.eye(6)
    cs={str(j):u for j,u in enumerate(cols)}
    vals={}
    for j,u in enumerate(cols):
        v,d=old.explicit(p,k,q,u)
        z=[e['Kn'][n]@u for n in ('a','b','rB','rL','k')]
        V=np.rad2deg(old.jlog(p[-1])@u[3:])
        vals[str(j)]=dict(feet_rate_bounds_m=[[[x,x] for x in a['E']] for a in d],
                     body_rate_bounds_m=[[x,x] for x in v[:3]],log_rate_bounds_deg=[[x,x] for x in V],
                     metrics_bounds=[[x,x] for x in z])
    result=e['mg'].window_rows(p,k,q,e['reference'],e['obj'],e['rows'],e['nmap'],cs,vals)
    groups={}
    for rr in result:
        groups.setdefault(rr['row'],[]).append(rr)
    assert len(groups)==413
    outp={}
    for key,rr in groups.items():
        assert len(rr)==6 and len(set(x['category'] for x in rr))==1
        q=rr[0]
        c=dict(key=key,category=q['category'],unit=q['unit'],margin=q['margin_lower'],original_source=q['source'])
        if q['category']=='内部':
            ar=np.array([z['consumption_upper'] for z in rr])-UNITS[q['unit']]
            if '中心线代理' in key or '整杆分侧代理' in key:
                ty='common'
            elif '最小奇异值' in key or 'N16输出雅可比σ最小' in key:
                ty='norm'
            else:
                ty='affine'
            c.update(coeff=ar,type=ty,rate_guard=UNITS[q['unit']])
        outp[key]=c
    return outp

def proxy_records(e,new):
    old=e['r'].j(P/'C_重点件对与同源导数.json','68行旧同源导数及最小特征来源')
    assert len(old)==68
    side={}
    for row in old:
        if row['exact_zero']:
            d=[0,0]
        else:
            ds=row['source']['derivative_per_pitch_rad_m']
            d=[min(a[0] for a in ds),max(a[1] for a in ds)]
        side[row['row']]=dict(rate=iv.mpf(d),origin='上轮68行，左Pitch率本轮重新传播，右侧为零')
    assert len(new)==10
    for row in new:
        assert row['key'] not in side
        d=row['derivative_d_per_pitch_m']
        if row['physical_side']=='R':
            d=[0,0]
        side[row['key']]=dict(rate=iv.mpf(d),origin='本轮胎环、轮毂、分侧')
    return side

def interval(v,a):
    return sum(x*iv.mpf(y) for x,y in zip(v,[(1.,1.),*a]))

def iv_hull(vals):
    return [min(a[0] for a in vals),max(a[1] for a in vals)]

def range_norm(mat,rect):
    center=np.r_[1.,[sum(r)/2 for r in rect]]
    radii=np.r_[0.,[(r[1]-r[0])/2 for r in rect]]
    v=np.linalg.norm(mat@center)
    rad=np.linalg.norm(mat,axis=0)@radii
    return np.array([max(0.,v-rad),v+rad])

def segment_model(e,U):
    old=e['old'];p=e['p'];k=e['k'];q=e['q']
    m=[old.explicit(p,k,q,u) for u in U.T]
    H=[]
    for i in (0,1):
        H.append(dict(line=[np.asarray([d[i][key] for v,d in m]).T for key in 'OCDPEWA'],
                  omega=np.asarray([d[i]['omega'] for _,d in m]).T,
                  turn=np.asarray([[v[16+3*i] for v,_ in m]]),
                  crank=np.asarray([[v[15+3*i] for v,_ in m]])*max(abs(e['nmap'][i]['gain']))*.024))
    return H

def common_rate(H,rect,extra):
    L=[]
    for h in H:
        body=np.amax([range_norm(mat,rect) for mat in h['line']],axis=0)
        ang=range_norm(h['omega'],rect)+range_norm(h['turn'],rect)
        crank=range_norm(h['crank'],rect)
        L.append(body+1.5*ang+crank)
    g=np.amax(L,axis=0)
    return [1000*(row+g)+.0003+np.array([-extra,extra]) for row in L]

def piece(e,dom,key,rect,U,C,window,proof,model):
    # Each scalar is evaluated from the exact same-point affine chart.
    # Velocity-norm terms are bounded about a coefficient box center
    # by the triangle inequality, without finite pose evaluations.
    I=e['mg'].I
    ii=[interval(row,rect) for row in C]
    ci=[max(abs(float(x.a)),abs(float(x.b))) for x in ii]
    err=sum(max(abs(x-float(y.a)),abs(x-float(y.b))) for col,row in zip(U,C) for x,y in zip(col,row))
    # Common speed sensitivity to the coefficient scatter. Each input
    # column is bounded by 4× the largest common speed coefficient in
    # that native unit (legacy 1.5 m lever allowance covers all pieces).
    hmap=common_rate(model,rect,min(.02,1e-6+err*5000))
    pitch=left_pitch(e,ii)
    # Physical a=1 and caps imply left Pitch positive on all rectangles
    # used here (split chart has gamma eliminated using a).
    assert float(pitch.a)>0,(dom,key,printed(pitch))
    ds={}
    for name,w in window.items():
        if w['category']!='内部':continue
        if w['type']=='common':
            before=list(hmap['LR'.index(name[0])])
        elif w['type']=='norm':
            v=np.array([float(sum(abs(z)*m for z,m in zip(w['coeff'],ci)))])
            before=[w['rate_guard'],float(v[0])+w['rate_guard']+1e-8]
        else:
            g=printed(sum(I(x,1e-8 if w['unit']=='deg' else 1e-9)*y for x,y in zip(w['coeff'],ii))+I(w['rate_guard']))
            before=g
        if name in proof:
            rr=proof[name]['rate']
            after=printed(-1000*rr*(pitch if name.startswith('L/') else I(0)))
            after=list(np.minimum(before,after))
        else:after=list(before)
        ds[name]=dict(m=w['margin'],old=before,new=after,type=w['type'])
    return ds

def ranges(ds,version,proof):
    checked=[]
    for name,x in ds.items():
        c0,c1=x[version]
        low=min(.5,x['m']/(4*c1)) if c1>0 else .5
        high=min(.5,x['m']/(4*c0)) if c0>0 else .5
        common=x['type']=='common' and (version=='old' or name not in proof)
        checked.append((low,high,name,name[0] if common else None,x['m']))
    checked.append((.5,.5,'0.500 mm封顶',None,0.))
    low=min(x[0] for x in checked)
    high=min(x[1] for x in checked)
    def select(L):
        h=min(x[1] for x in L)
        return [x[2] for x in L if x[0]<=h+1e-11 and (x[3] is None or not any(z[3]==x[3] and z[4]<x[4]-1e-10 for z in L))]
    active=select(checked)
    second=select([x for x in checked if x[2] not in active]) if len(active)<len(checked) else []
    return dict(H_mm=[float(np.nextafter(low,-np.inf)),min(.5,float(np.nextafter(high,np.inf)))],
          possible_control=active,possible_next=second)
    
def eval_h(e,dl,window,proof,u,label,domain,coeff=None):
    ci=coeff if coeff is not None else [[e['mg'].I(v,2e-8)] for v in u]
    vals=piece(e,domain,label,[],np.asarray(u)[:,None],ci,window,proof,segment_model(e,np.asarray(u)[:,None]))
    dl.pieces[domain]+=1
    assert dl.pieces[domain]<=128
    for v in ('old','new'):
        dl.sweep(domain,label,v,window)
    return {v:ranges(vals,v,proof) for v in ('old','new')}

def run(e,ledger,wheel,b): 
    W=form(e)
    S=proxy_records(e,wheel)
    assert len(S)==78
    baseline=e['r'].j(P/'C_全域尺度与控制集合.json','D0原64分片上轮H1证书')
    assert len(baseline['tiles'])==64
    # Same pre-revision norm rule, same reduced H1 carried forward.
    h1=[baseline['full_new_H'][0],baseline['full_new_H'][1]]
    oldkeys=list(W)
    assert set(oldkeys)=={r['row'] for r in e['prev_new'] if r['direction']=='原路线延续'}
    pnew={}
    for i in range(6):
        row=e['mg'].I(i==2)
        pnew[i]=row
    tiles=[];matrix=[]
    for dom in ('D0','D1','D2'):
        C,U,_,free=exact_shape(e,dom,False,False)
        if dom=='D0':
            domain=[(f'{i}/{j}',[[.75+i*.25/8,.75+(i+1)*.25/8],[j/256,(j+1)/256]]) for i in range(8) for j in range(8)]
        else:
            # Cover the full independent box before extra constraints.
            # z and omega_Z are partitioned without excluding any
            # admissible directions; some pieces may contain extra speeds.
            domain=[]
            z=free.index(1); yaw=free.index(5)
            for i in range(8):
                for j in range(8):
                    box=[[-1.,1.] for u in free]
                    box[z]=[-1+i*.25,-1+(i+1)*.25]
                    box[yaw]=[-1+j*.25,-1+(j+1)*.25]
                    domain.append((f'{i}/{j}',box))
        model=segment_model(e,U)
        for label,rect in domain:
            ledger.pieces[dom]+=1
            for v in ('old','new'):
                ledger.sweep(dom,label,v,oldkeys)
            values=piece(e,dom,label,rect,U,C,W,S,model)
            for row,d in values.items():
                matrix.append(dict(domain=dom,piece=label,row=row,margin_lower=d['m'],old_upper_enclosure=d['old'],new_upper_enclosure=d['new']))
            before,after=[ranges(values,v,S) for v in ('old','new')]
            # Carry the exact monotonicity from min(old,new), not from
            # independent reported envelopes.
            tiles.append(dict(domain=dom,index=label,coords=free,box=rect,old=before,new=after,
                   delta_H_lower_mm=max(0,after['H_mm'][0]-before['H_mm'][1]),
                   delta_H_upper_mm=after['H_mm'][1]-before['H_mm'][0]))
    witnesses=[]
    for item in b:
        if item.get('nominal_witness_u') is None:continue
        dom=item['domain']
        name=item['case']['id']
        coords=[1.,*map(lambda x:float(F(x)),item['attaining_free_coords'])]
        ci=[[sum(iv.mpf(x)*e['mg'].I(y,1e-15) for x,y in zip(row,coords))] for row in item['exact_input_affine_intervals']]
        h=eval_h(e,ledger,W,S,item['nominal_witness_u'],name,dom,ci)
        witnesses.append(dict(domain=dom,query=name,window_scale=h))
    reg=[]
    for rec in e['case']:
        reg.append(dict(case=rec['case'],H2=eval_h(e,ledger,W,S,rec['u'],rec['case'],'D0')))
    tab('C_原表413物理行.csv',list(W.values()))
    tab('C_全域分片逐行重排.csv',matrix)
    out('C_全域分片尺度.json',dict(tiles=tiles,old_definition='H0原共速范数；H1上轮68行；H2增加本轮10行',D0_previous_H1_mm=h1,
         reference_four=reg,witness_windows=witnesses,
         coverage='D0按αβ原64分片。D1/2按严格式消元后的自由输入盒分片；多余输入仅用于保守外包。内域工况用实际见证另证，不能由外包点推断可行。',
         new_rate_origin={k:v['origin'] for k,v in S.items()},
         controls_note='可能首控/次紧随分片发布。对同向同原余量 min 上界严格保证 H2≥H0，H2≥H1；无正消耗候选保留封顶。'))
    return W,S,tiles,witnesses,reg
