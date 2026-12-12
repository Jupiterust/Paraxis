"""D desk audit. Reads archives only. Never imports analytical/solver entry points."""
from ledger import *
import csv,zipfile,io,sys
import numpy as np
if not __debug__:raise RuntimeError('require checks')
index={}
folders={c:next(P.glob(c+'包_*')) for c in 'ABC'}
marks=['CA2C4088B181CCAA9AB01F315F600762DD24596A9EB429F20C70B54A68BBC172',
       'F4D5ACF60B5025F6B548C54A41370970D93BCC38ECCEDC0D337653A1670805CD',
       'C917C08C11858F0A780ADEB0F6930B14B39E2626D6C88CC43E4FEF9C49514DAB']
zips=['A4D63202B03CE49F96A1B564183D8E12DD890165DDF9ABB90380C90A51EB7C0D',
      '44CD5AD3919B02A3A31427CEDA722EE5F8153DD1CCC5B4F06ABDD193E17BC3EC',
      'C780B77C984BE9C681C5B143CB0C54EF279F192D8A6C075B2A3A2B5ADEA4E945']
def record(p,ref,group):
    p=p.resolve()
    data=p.read_bytes();a=fp(data)
    require(ref in (a,a['sha256']),('fingerprint',p,ref,a))
    row=index.setdefault(str(p),dict(expected=ref,actual=a,groups=[]))
    require(a==row['actual'],p)
    if group not in row['groups']:row['groups'].append(group)
    return data
def obj(p):return json.loads(p.read_bytes())
def tape(p):return list(map(json.loads,p.read_bytes().splitlines()))
def manifest(p,h,group):
    d=json.loads(record(p,h,group))
    for n,ref in d.items():record(p.parent/n,ref,group)
    return len(d)
def save(n,content):
    with (D/n).open('x',encoding='utf8') as f:json.dump(content,f,ensure_ascii=False,indent=1,allow_nan=False)
def table(n,fields,rows):
    with (D/n).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)
def check_archives():
    manifest(P/'送审指纹.json','4AFFF091D6C9AD821D9209A2BB39722BC1CE4F35A03BB04E1DA01145A7274FBB','task')
    manifest(P/'A-B-C技术补充_交付指纹.json','CF644FAC1A42342EEE833E7E7BA4E2F05F706864EF5B1B30146E07B7DBB44BDA','supplement')
    packages={}
    for c,h,ziphash in zip('ABC',marks,zips):
        folder=folders[c];n=manifest(folder/(c+'包交付指纹.json'),h,c)
        zp=next(P.glob('A包_*.zip' if c=='A' else 'F1_'+c+'包_*.zip'))
        data=record(zp,ziphash,'sealed_zip')
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            names=z.namelist()
            require(z.testzip()==None and len(names)==len(set(names)),zp)
            mapping=json.loads(z.read('input_paths.json')) if c!='A' else {}
            require(len(names)==n+1+len(mapping)+int(c!='A'),zp.name)
            for name in names:
                if name=='input_paths.json':continue
                p=Path(mapping[name]) if name in mapping else folder/Path(name).name
                require(z.read(name)==p.read_bytes(),name)
            packages[c]=dict(files=n,zip_name=zp.name,zip_sha256=ziphash,zip_entries=len(names),mapped_inputs=len(mapping))
    a=folders['A']
    orig=obj(P/'F1双后端格力交接_依赖指纹.json')
    prev=obj(a/'A包原件指纹复核.json')
    require(len(prev)==346 and prev.keys()==orig.keys(),'A index')
    for n,v in prev.items():
        require(v['matched'] and v['expected']==v['actual']=={k:orig[n][k] for k in ['bytes','sha256']},n)
        record(R/n,v['expected'],'A346')
    t=tape(a/'A包持久流水.jsonl');s=obj(a/'A包验收与放行状态.json')
    require(t[0]['task_sha256']==digest(task) and t[-1]['result']==fp((a/'A包验收与放行状态.json').read_bytes()),'A result')
    require(len(t)==9 and not t[1]['three_party_approval_confirmed'] and not t[-1]['further_package_released'],'A history')
    require(t[-1]['cumulative']==12530 and not any(t[-1]['actual'].values()) and s['synthetic_pass'],'A budget')
    require(s['physical_key']==key and s['mass_kg']==15 and s['per_foot_N16_kg']==.65 and s['wheel_gap_lower_m']>0,'model')
    sig=t[1]['analysis_Agent_1']
    record(P/sig['path'],sig['sha256'],'A technical signature')
    return packages,s
def readrows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def audit(c,b,state):
    p=folders[c];t=tape(p/(c+'包持久流水.jsonl'));inp=p/(c+'包输入指纹.json');res=p/(c+'包验收结果.json')
    d=obj(res);src=obj(inp);base=state['backends'][b]
    ops=['binding','bound','reserve_segment','segment_saved','reserve_snapshot','snapshot_saved','reserve_review']+['review_component']*3+['review_end']
    require([v['operation'] for v in t]==ops and [v['label'] for v in t[7:10]]==list('ZPH'),'ops')
    require(all(v['monotonic_ns']<=z['monotonic_ns'] for v,z in zip(t,t[1:])),'order')
    require(all(v['n']==1 for v in t if v['operation'].startswith('reserve_')),'reservations')
    require(all(v['backend']==b and v['package']==c and v['physical_key']==key and not any(v[k] for k in ('LP','root','pose','correction')) for v in t),'ledger')
    require(t[1]['index']==digest(inp) and t[-1]['sha256']==digest(res) and t[-1]['passed'] and d['passed'] and d['backend']==b and d['total']==12530 and d['key']==key,'receipt')
    require(t[0]['code']==src['code'],'code')
    for n,v in src['code'].items():record(p/n,v,c+'code')
    for n,v in src['inputs'].items():
        require(v['expected'] in (None,v['actual'],v['actual']['sha256']),n)
        record(Path(n),v['actual'],c+'input')
    for n,v in src['modules'].items():require(fp(Path(n).read_bytes())==v,('module',n))
    seg=p/(b+'_完整参数线段.npz');mid=p/(b+'_中点格力.npy')
    require(digest(seg)==t[3]['sha256'] and digest(mid)==t[5]['sha256'],'force chain')
    require(base['technical_binding_pass'] and d['strict_zero_columns']==144,'binding')
    model=R/(b+'_同姿冻结力学矩阵.npz')
    require(digest(model)==base['structure']['frozen_matrix_sha256'],'model fingerprint')
    refs=[];arr={}
    with np.load(seg,allow_pickle=False) as segfile, np.load(model,allow_pickle=False) as f:
        require(str(segfile['key'])==key and not segfile['wheel'].any(),'key/wheels')
        for label,slot in [('Z','zero'),('P','positive')]:
            z=base[slot]; paths={k:R/z[k] for k in ('bill','matrix','vector','result')}
            for n,r in paths.items():require(digest(r)==z[n+'_sha256'],(label,n))
            vector=obj(paths['vector']);accepted=obj(paths['result'])
            require(accepted['physical_key']==key and accepted['passed'] and not accepted['issues'],'endpoint')
            for q,k in [(label,'vector_field'),('e'+label,'error_field')]:
                require(segfile[q].shape==(4321,) and segfile[q].tobytes()==np.asarray(vector[z[k]],dtype='float64').tobytes(),(label,k))
            arr[label]=segfile[label];arr['e'+label]=segfile['e'+label]
            with np.load(paths['matrix'],allow_pickle=False) as m:
                for n,v in [('world','points'),('local','local'),('area','area'),('side','sides')]:
                    require(np.array_equal(segfile[n],m[n]) and np.array_equal(m[n],f[v]),(label,n))
                require(np.array_equal(m['eq'][:,:4320],f['Aeq']) and np.array_equal(m['b'],f['b']) and len(m['u'])==11552+(label=='P'),'matrix')
            refs.append(dict(label=label,files={k:dict(path=str(r),sha256=digest(r)) for k,r in paths.items()},archived_right=z['right_interval']))
    arr['H']=np.load(mid,allow_pickle=False)
    with np.load(p/(b+'_中点误差.npz'),allow_pickle=False) as err:
        arr['eH']=err['eH'];require(max(err['rho_upper'])==t[5]['rho_max'],'rho')
    summary={}
    for tag in 'ZPH':
        a=d['records'][tag];w=a['work']
        require(a==obj(p/(b+'_'+tag+'_验收.json')),'detail')
        work,bnd,contact=[readrows(p/(tag+'_'+g+'.csv')) for g in ('work','bounds','contact')]
        for rows,n,num in [(work,11553,'index0'),(bnd,4321,'col0'),(contact,1440,'grid0')]:
            require(len(rows)==n and all(int(x[num])==i for i,x in enumerate(rows)),(tag,num))
        require(max(float(x['excess_hi']) for x in work)==w['row_excess_hi']==float(work[w['row0']]['excess_hi']) and min(float(x['headroom_lo']) for x in work)>=0,'work report')
        require(max(float(x[y+'_excess_hi']) for y in ['upper','lower'] for x in bnd if x[y+'_excess_hi'])==w['col_excess_hi']==float(bnd[w['col0']][w['edge']+'_excess_hi']) and w['col_headroom_lo']>=0,'edge')
        require(all(float(row['x'])==v and float(row['e'])==e for row,v,e in zip(bnd,arr[tag],arr['e'+tag])),'CSV identity')
        require(all(min(float(row[f]) for f in ['normal_lo','pressure_margin_lo_N']+['friction_slack_lo_N_'+str(k) for k in range(8)])>=0 for row in contact),'contact summaries')
        require(max(float(row['pressure_hi_kPa']) for row in contact)==max(g['peak_kPa_hi'] for g in a['feet'])<=80,'pressure')
        require(all(len(rows)==6 and all(x['abs_hi']<=x['limit'] for x in rows) for rows in a['balance'].values()),'six balance')
        for side in a['feet']:
            require(min(side['weighted_slack_Nm_lo'])>=0 and all(hi<=tol for hi,tol in side['residual_upper_and_tolerance'].values()),'port/coP')
        require(not np.any(a['wheel_forces_N']) and min(x['margin_lo'] for x in a['axes'])>=0,'wheel and capacity')
        require(a['feet'][1]['normal_N']==[0,0] if tag=='Z' else 0<a['feet'][1]['normal_N'][0]<=a['feet'][1]['normal_N'][1]<1,'normal')
        summary[tag]=dict(left=a['feet'][0]['normal_N'],right=a['feet'][1]['normal_N'],peak_kPa=max(g['peak_kPa_hi'] for g in a['feet']),
                          work=w,weighted_CoP_Nm=[g['weighted_slack_Nm_lo'] for g in a['feet']],CoP_mm=[g['cop_mm'] for g in a['feet']])
    axes=readrows(p/(b+'_十二轴全段.csv'))
    require(len(axes)==12,'axis length')
    for i,ax in enumerate(axes):
        for tag in 'ZPH':
            a=d['records'][tag]['axes'][i]
            require(ax['axis']==a['name'] and float(ax[tag+'_Nm'])==a['tau'] and float(ax[tag+'_guard'])==a['guard'],'axis CSV')
        require(float(ax['segment_margin_lower_Nm'])==d['segment_axis_margin_lower_Nm'][i]==min(d['records'][k]['axes'][i]['margin_lo'] for k in 'ZP'),'axis minima')
    require(axes[int(np.argmin(d['segment_axis_margin_lower_Nm']))]['axis']==d['controlling_axis'],'control axis')
    right=refs[1]['archived_right']
    require(right[0]<=summary['P']['right'][0] and right[1]>=summary['P']['right'][1],'outward')
    return dict(backend=b,package=c,technical_result='PASS within frozen tolerances',matrix_sha256=digest(model),
                independent_sources=refs,inputs=len(src['inputs']),runtime_module_records=len(src['modules']),ledger_rows=len(t),
                ZPH=summary,rod_envelopes=d['rods'],right_public_interval=right,minimum_margin_Nm=min(d['segment_axis_margin_lower_Nm']),
                controlling_axis=d['controlling_axis'],receipts=[digest(inp),digest(seg),digest(mid),digest(res)]),axes

def main():
    event('reserve_archive_audit',script=digest(Path(__file__)))
    packages,state=check_archives()
    event('source_check',upstream=346,packages=packages)
    out={};axes={}
    for c,b in [('B','C'),('C','D')]:
        out[b],axes[b]=audit(c,b,state)
        event('linked',backend=b,receipts=out[b]['receipts'],runtime_records=out[b]['runtime_module_records'])
    require(out['C']['matrix_sha256']!=out['D']['matrix_sha256'],'matrix separation')
    for x,y in zip(axes['C'],axes['D']):
        require(x['axis']==y['axis'] and x['capacity_Nm']==y['capacity_Nm'],'axis alignment')
    table('十二轴同单位对照.csv',['axis','capacity_Nm']+[b+'_'+f for b in 'CD' for f in
          ['Z_Nm','P_Nm','margin_lower_Nm','endpoint']],
          [[l['axis'],l['capacity_Nm']]+[a[f] for a in [l,r] for f in
          ['Z_Nm','P_Nm','segment_margin_lower_Nm','control_endpoint']] for l,r in zip(axes['C'],axes['D'])])
    save('联合证据索引.json',index)
    save('联合封账结果.json',dict(physical_key=key,release=['JP'],external_reviews={'Agent1':None,'Agent2':None,'JP_final':None},
         A_start_three_party_confirmed=False,packages=packages,coverage=out,source_registry=346,
         authority='D only. No further research.',scope='Two separate static force paths on a single frozen pose under original tolerances.',
         original_total=12530,total=12530,remaining=11470,new_LP=0,new_roots=0,new_pose=0,correction=0,
         prior_segment_snapshot_review_per_backend=[1,1,1],new_segment_snapshot_review=[0,0,0],original_certificate=1,promoted=0))
    event('archive_audit_done',index_sha256=digest(D/'联合证据索引.json'),summary_sha256=digest(D/'联合封账结果.json'))
    print('OK',len(index),packages)
if __name__=='__main__':
    try:main()
    except Exception as e:
        event('audit_exception',detail=repr(e));raise

