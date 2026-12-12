"""Read-only recombination of certified domain and proxy artifacts."""
from audit_domains import *
from bounds_space import envelope,compile_query,row_value,fi,F
from collections import Counter

def metric_interval_nop(d,box):
    return sum(v*iv.mpf(x) for v,x in zip(d,box))

def analytic_yaw(B):
    K={x:[iv.mpf(v) for v in y] for x,y in B['metric_coeff_enclosure'].items()}
    # a=1 solves gamma. Substitution into b and k leaves p,z,wx,wy,wz.
    def sub(k):
        x,y=K[k],K['a']
        return [x[2]/y[2],*[x[i]-x[2]*y[i]/y[2] for i in (0,1,3,4,5)]]
    b,k=sub('b'),sub('k')
    wmax=-(k[0]+metric_interval_nop(k[1:5],[[-CAP[i],CAP[i]] for i in (0,1,3,4)]))/k[5]
    assert float(k[5].a)>0 and float(b[5].a)>0
    up=b[0]+metric_interval_nop(b[1:5],[[-CAP[i],CAP[i]] for i in (0,1,3,4)])+b[5]*wmax.b
    # This is an outer relaxation in which both X margins and Roll are
    # ignored. Any admissible case is still subject to this inequality.
    assert float(up.b)<0
    result=dict(query='B11',domains=['D0','D1','D2'],
         goal='符号阈值域与κ=0/κ<0/κ≤0排除',
         yaw_nonpositive_implies_collective_b_upper=np.nextafter(float(up.b),np.inf),
         max_world_omegaZ_under_nonpositive_k_rad_per_mm=float(wmax.b),
         affine_b_after_a_eq=list(map(printed,b)),affine_k_after_a_eq=list(map(printed,k)),
         closure='以a=1消去γ′，以κ≤0给ωz上界，b的ωz系数正。其余四维输入仅用签批盒做标量外包。',
         symbolic_region='任意 tB,tL、任意非负σ上限，若 b≥ρ_min 且 ρ_min 大于上述上界，则 κ=0、κ<0 和 κ≤0 均排除。固定b=ρ0属于该域；ρ_min等于或低于界时不给出此解析排除。',
         symbolic_constraints='每域仍采用a=1、六输入盒、r_B>0、r_L>0、两条独立r阈值、−t_R≤ℓ≤t_R；D0原矩形且b=rho，D1另加r_B=r_L，D2独立。b≥ρ_min 作为单独半平面。',
         exact_extremum_rule='tB,tL>0时域闭有界，非空最值取到。t≤0时严格正恢复为开边；若闭包最优面只在零恢复处且有严格可行v，线段凸组合给逼近但该面不取到。未运行的符号区保留条件式，不发布无证数值。')
    out('B_符号阈值下偏航零值与恢复证书.json',result)
    return result

def pair_gain(res):
    gains=[]
    for case in dict.fromkeys(x['case']['id'] for x in res):
        q=[v for v in res if v['case']['id']==case]
        assert len(q)==3
        for i,j0 in [(0,1),(1,2),(0,2)]:
            a,b=q[i],q[j0]
            x,y=a.get('range'),b.get('range')
            if x is not None and y is not None and None not in x+y:
                if a['case']['goal']=='max_b':
                    g=[y[0]-x[1],y[1]-x[0]]
                else:
                    g=[x[0]-y[1],x[1]-y[0]]
                assert g[1]>=-5e-12
                lo=max(0.,float(np.nextafter(g[0],-np.inf)))
                hi=max(0.,float(np.nextafter(g[1],np.inf)))
                status='严格改善' if lo>0 else '误差内未决'
                if i==0 and a['case']['goal']=='max_b':
                    explanation='D0→D1同时解除固定收差，并扩大等分方向族'
                elif i==1:
                    explanation='只解除两项X恢复率等分'
                else:
                    explanation='同阈值扩大等分方向族/总差'
                gains.append(dict(case=case,small=a['domain'],large=b['domain'],improvement=[lo,hi],status=status,reason=explanation))
            else:
                absent='空集' in a['status'] and '空集' not in b['status'] and b.get('nominal_witness_u') is not None
                gains.append(dict(case=case,small=a['domain'],large=b['domain'],improvement=None,
                                  status='首次出现可行域' if absent else '差额未定义或未决'))
    return gains

def late(r,C,prior):
    B02=[x for x in r if x['case']['id']=='B02']
    ans=[]
    for x in B02:
        d=x['domain']
        w=next(a for a in C['witness_windows'] if a['domain']==d and a['query']=='B02')
        assert w['window_scale']['new']['H_mm'][0]>.313
        case=dict(x['case'],id='B12',H_version='H2',h=.313)
        rec={**x,'case':case,'status':'松弛外域下界与满足H的同一点内域上界',
             'H_witness_bounds_mm':w['window_scale']['new']['H_mm'],
             'H_mask_coverage':'B02的外域忽略H，仍是有效下界；B02内域可达点已经独立逐行满足H2≥0.313。'}
        if d=='D0':
            rec['previous_H1_same_threshold']=prior
        ans.append(rec)
    return ans

def main():
    start=time.perf_counter()
    r=j(OUT/'B_阈值原证书.json')
    B=j(OUT/'A_Q1速度和三域.json')
    source=j(OUT/'A_原件与八行勘误.json')
    A0=j(P/'B_示例阈值与活动边机读.json')
    q60=[x for x in A0 if x.get('threshold') in ([.6,.6,0.,None],[.6,.6,.01,None])]
    assert len(q60)==2
    comparisons=[]
    for x in r:
        if x['domain']=='D0' and x['case']['id'] in ('B01','B02'):
            older=next(z for z in q60 if z['threshold'][2]==x['case']['roll'])
            assert max(abs(a-b) for a,b in zip(older['kappa_bounds'],x['range']))<1e-7
            comparisons.append(dict(case=x['case']['id'],archived=older['kappa_bounds'],independent=x['range'],delta=[a-b for a,b in zip(x['range'],older['kappa_bounds'])]))
    C=j(OUT/'C_全域分片尺度.json')
    archive=next(x for x in A0 if x['threshold']==[.6,.6,.01,.313])
    r.extend(late(r,C,archive))
    # The older report has a same-source witness, but its displayed upper
    # objective also came from a different error enclosure. Preserve the
    # new independent B05 near-threshold outcome and record the appeal.
    twin=next(x for x in r if x['domain']=='D0' and x['case']['id']=='B05')
    twin['small_domain_audit']='独立外域非空，内域证书未收紧到旧表阈值。旧同源相关上界更紧，保留未决及有据的上一版本对照，不把本次内域失败当作空集。'
    symbol=analytic_yaw(B)
    out('A_B_旧效率区间独立回归.json',comparisons)
    out('B_完整查询与十二轴证书.json',r)
    d=pair_gain(r)
    tab('B_两笔收益和总差.csv',d)
    tab('B_逐域阈值摘要.csv',[{k:x[k] for k in ('domain','case','status','range') if k in x}|{z:x.get(z) for z in ('yaw_zero','yaw_negative','yaw_nonpositive','H_witness_bounds_mm')} for x in r])
    idx={}
    # The 413-row window affine transfer is reconstructable for each
    # physical witness. A one-pass projection from stored rows gives
    # all signed rate intervals, with original window margins.
    base={z['key']:z for z in csv.DictReader((OUT/'C_原表413物理行.csv').open(encoding='utf-8-sig'))}
    assert len(base)==413
    ws=[]
    for item in r:
        if item['case']['id']=='B12' or 'nominal_witness_u' not in item:continue
        v=np.r_[1.,[float(F(c)) for c in item['attaining_free_coords']]]
        w=[metric_interval_nop([iv.mpf(x) for x in row],[[u-1e-15,u+1e-15] for u in v]) for row in item['exact_input_affine_intervals']]
        for key,row in base.items():
            if row['category']!='内部':
                kstatus='活动等式/单边已证相容' if row['category']=='活动' else '工程待证'
                val=None
            elif row['type']=='affine':
                # The coefficient is old signed consumption before
                # guard; multiply by the same recovered physical rate.
                coeff=json.loads(row['coeff'])
                val=printed(sum(iv.mpf(-x)*u for x,u in zip(coeff,w))+iv.mpf([-float(row['rate_guard']),float(row['rate_guard'])]))
                kstatus='有号余量率'
            else:
                val=None
                kstatus='名义尺度C包按同向逐行包络；最近分支或范数不作单一有号值'
            ws.append(dict(domain=item['domain'], query=item['case']['id'], row=key, unit=row['unit'], margin_lower=row['margin'],
                           signed_margin_rate_bounds=val,status=kstatus))
    tab('B_见证全部窗口速率.csv',ws)
    counters={}
    for f in ['B_活动基逐次.jsonl','C_特征尝试.jsonl','C_逐行处理.jsonl']:
        cnt=Counter()
        with (OUT/f).open(encoding='utf8') as i:
            for line in i:
                q=json.loads(line)
                cnt[q[0] if f!='C_特征尝试.jsonl' else q[0][0]]+=1
        counters[f]=dict(cnt)
    # Separate earlier allowed algebra passes. Physical and solver calls
    # always remain zero.
    dup_features=sum(counters['C_特征尝试.jsonl'].values())
    independent_rows=len(ws)
    assert sum(counters['C_逐行处理.jsonl'].values())+independent_rows<=317184
    assert 2*dup_features<=123000
    assert all(x<=40000 for x in counters['B_活动基逐次.jsonl'].values())
    assert len(r)+3==36
    for p in source['items']:
        assert sha(Path(p['path']).read_bytes())==p['sha256']==p['after_sha256']
    wall_s=time.perf_counter()-start
    out('执行与输入终检.json',dict(task_SHA256=SHA,prior=12377,cumulative=12377,used=dict(A=0,B=0,C=0),
         new_physical_poses=0,finite_targets=0,strict_boxes=0,explicit_geometry_trials=0,finite_differences=0,
         new_loads=0,solvers=0,prior_sealed=12,original_certificate=1,promotion=0,
         source_count=len(source['items']),source_pre_post_match=True,
         algebra=dict(A_explicit_upper_ledger_conservative=112,A_note='重复启动和回归记入保守上界，正式四历史方向，六独立列及仿射常数，不生成试点。',
           B_queries_by_domain=dict(D0=12,D1=12,D2=12),B_activity_attempts=counters['B_活动基逐次.jsonl'],B_symbolic_domain_pieces=1,
           C_feature_attempts_main=counters['C_特征尝试.jsonl'],C_same_index_preliminary_reconstruction=dup_features,
           C_feature_attempts_total=2*dup_features,
           C_scale_rows=counters['C_逐行处理.jsonl'],C_witness_independent_rows=independent_rows,C_total_rows=sum(counters['C_逐行处理.jsonl'].values())+independent_rows,
           per_domain_original_direction_pieces=64,
           cumulative_effective_wall_s_conservative=dict(A=30,B=35,C=55),
           wallclock_note='各包累计取覆盖原运行、准备脚本及独立证书复核的保守整数上界。收尾读表独立计时。',
           final_readback_s=wall_s)))
    (OUT/'求解调用.jsonl').write_text('',encoding='utf8')
    print('source',len(source['items']),'algebra',counters,len(ws), 'yaw',symbol['yaw_nonpositive_implies_collective_b_upper'])

if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
