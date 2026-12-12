"""Prove same-Q1 inclusion using archived certificates, without stage search."""
from study import *

def dot(a,b):
    return math.fsum(x*y for x,y in zip(a,b))

def neg(a):
    return [-x for x in a]

def formula_rows(k,rows):
    ret=[]
    for row in rows:
        key=row['key']; typ=row['type']; category=row['category']
        if category=='内部':
            if typ=='affine':
                rule='d_i=L_j(v_i)；L_j=−原有号消耗系数'
                pred='m^-+ε min(0,d_1^-,d_1^-+d_2^-)，单阶段省略第三项'
            elif typ in ('common','norm'):
                rule='逐段以同一代理版本 c_j^+(v_i) 上包消耗，距离/特征切换不加为同一导数'
                pred='m^-−ε max(0,c_1^+,c_1^++c_2^+)；c_i若仅知非负范数上界则更保守'
            else:
                raise AssertionError((key,typ,category))
            verdict='无具名两阶段见证，按同段向量及共同尺度判定'
        elif category=='活动':
            rule='逐段判等式或原单边；可加性由同源关系维持'
            pred='不对零间隙行使用正余量/速度比'
            verdict='保持同点一阶活动约束'
        else:
            rule='工程待证'
            pred='不借用工程代理给于通过结论'
            verdict='原证据等级'
        ret.append(dict(key=key,category=category,unit=row['unit'],m_lower=row['margin'] or None,
            coefficients=json.loads(row['coeff']) if row['coeff'] else None,registered_rate_guard=row['rate_guard'] or None,
            per_stage=rule,prefix_lower=pred,net='同源线性行d_1+d_2；代理各段耗界保守相加',
            epsilon_bound='若最紧累计消耗C^+>0，则ε≤m^-/C^+；需要保持严格正隙时取严格小于',
            failure_condition='若ε下中间前缀上界<0则越窗；下界<0仅未证',
            ordering=verdict))
    assert len(ret)==413
    return ret

def resources(k,u):
    inp=[]
    axes=[]
    for i,tag in enumerate(NAMES):
        v=u[i]
        inp.append(dict(name=tag,unit='mm/mm' if i<2 else 'rad/mm',
            cap=CAP[i],stages_symbolic='vi 分量',signed_sum='Σv_ij / A',
            abs_total='Σ |v_ij| / A',cancel='Σ |v_ij| − |Σv_ij| ≥0（需净率时除 A）',
            direct_nominal_signed=v,direct_nominal_abs=abs(v),direct_cancel=0))
    for i,L in enumerate(k['actuator_coeff_rad']):
        j=dot(L,u)
        axes.append(dict(name=axis_name(i),unit='rad/mm',J12=L,signed_stage='J_j v_i',
            signed_sum='J_j Σv_i / A',abs_total='Σ|J_j v_i|/A ≥ |J_j u|',
            cancel='Σ|J_j v_i|−|J_j Σv_i|≥0；往返两程均计',direct_nominal_signed=j,direct_nominal_abs=abs(j),direct_cancel=0,
            sign_reference='腿轴原读角或N16物理外向输出，沿用正方向'))
    return inp,axes

def pack_b(book):
    with book.pack('B','六具名净性能查询'):
        assert jr(OUT/'A_Q1回归.json')['passed']
        io=Inputs(book,jr(OUT/'A_输入清单.json'))
        with book.operation('readonly','B使用的固定Q1证书'):
            k=io.j(P/'A_Q1速度和三域.json','同源齐次约束和轴映射')
            b=io.j(P/'B_符号阈值下偏航零值与恢复证书.json','上轮B11')
            r=io.j(P/'B_完整查询与十二轴证书.json','上轮B02/D2')
            rows=io.csv(P/'C_原表413物理行.csv','逐一窗及特殊行定义')
            witness=next(x for x in r if x['domain']=='D2' and x['case']['id']=='B02')
            u=witness['nominal_witness_u']
            hi=b['yaw_nonpositive_implies_collective_b_upper']
            a0=k['b_fixed']
            b02_range=witness['range']
            assert hi<-1.318725 and min(a0)>0
            assert len(u)==6 and len(b02_range)==2 and min(b02_range)>0
            assert witness['case']['fixed'] and witness['case']['tB']==witness['case']['tL']==.6 and witness['case']['roll']==.01
        query_rows=[]
        fproof={
          'P-ADD':'每段用同一Q1六输入映射，Gv_i=0,Nv_i≥0。A=Σa(v_i)>0，u=Σv_i/A。线性保证Gu=0、Nu≥0、a(u)=1。净附加阈值必须原样核验。',
          'P-T':'逐轴 |u_j|≤Σ|v_ij|/A≤c_j；同样直接方向在N/T的逐轴输入资源相同。只有各段X阈值要求时，再以同一口径逐段验收，附加限制不能扩大可行集合。',
          'P-B11':'上轮B11覆盖a=1、原六输入界的D2外域，κ≤0推出b≤已证负上界。故净b≥0时κ=0及κ<0均排除。',
          'P-B02':'上轮B02/D2为相同ρ0、两项X≥0.60和净Roll≤0.010的直接对照。净映射把任何合规段组合送回原直接域。组合最优不小于直接最优，达性与严格差距仍无具名证据。',
          'P-PFX':'每个线性窗口按固定有号行加法，不对逐阶段max或绝对值先加来充当净值。对中间尺度ε，真实逐段执行仍需独立路径证据。'
        }
        previous={}
        for i,order in enumerate(('直接降足','等高后降足','暂升后降'),1):
            for group in (1,2):
                qid=f'B{2*(i-1)+group:02d}'
                key=i-1
                with book.operation('query',qid):
                    for resource in ('N','T'):
                        with book.operation('comparison',qid+'/'+resource,query=qid) as attempt:
                            seq=attempt['sequence']
                            base='B11上轮' if group==1 else 'B02/D2上轮'
                            book.cache(base,h(io.obj[(P/('B_符号阈值下偏航零值与恢复证书.json' if group==1 else 'B_完整查询与十二轴证书.json')).resolve()]))
                            if key==0:
                                previous[(group,resource)]=seq
                            allow=['a(v₁)>0','a(v₁)=0且v₁≠0，a(v₂)>0','a(v₁)<0且v₁≠0，a(v₂)>0且A>0'][key]
                            assert b02_range[0]<=b02_range[1]
                            outcome='κ=0与κ<0分别排除' if group==1 else ('直接最优区间复用' if key==0 else '可证无法优于同资源直接对照；相等及达到性未决')
                            query_rows.append(dict(query=qid,resource=resource,sequence=seq,order=order,stage_constraint=allow,net_requirement='净b≥0，r_B>0且r_L>0' if group==1 else '净b=ρ₀，r_B和r_L各≥0.60，净σ≤0.010°/mm',
                                resource_rule='|Σ v_ij|/A≤c_j' if resource=='N' else 'Σ|v_ij|/A≤c_j，同时满足N',
                                direct_comparison_sequence=previous[(group,resource)],evidence=base,coverage='执行归档回代' if key==0 else '已由同源叠加证书覆盖',
                                outcome=outcome,zero_yaw='排除' if group==1 else '已由正下界排除',negative_yaw='排除' if group==1 else '已由正下界排除',
                                signed_outer_b_upper_mm_per_mm=hi if group==1 else None,
                                kappa_bound=b02_range if group==2 else None,
                                exact_bound_scope='B02区间约束直接域最优；对阶段组合只可引用该直接最优的下界' if group==2 else 'b≤负上界',
                                formulas=['P-ADD','P-T','P-B11' if group==1 else 'P-B02','P-PFX'],
                                stage_performance='机械、接触、水平逐段验收；若将性能也逐段强制，采用未除以降足量的带号增量，域只会收缩。等高或升足段的单位降足阈值不适用。',
                                finite_attainment='直接见证沿用旧Q1一阶证书' if key==0 and group==2 else ('无数值段见证' if key>0 else '零或负偏航被排除')))
        with book.operation('readonly','B向量账、逐窗前缀表达式和归档直接对照'):
            ips,axs=resources(k,u)
            assert len(ips)==6 and len(axs)==12
            s0=[L for L in ('a','b','rB','rL','k','roll')]
            vals={key:dot(k['metric_coeff'][key],u) for key in s0}
            assert abs(vals['a']-1)<1e-11 and max(abs(vals['b']-sum(a0)/2),0.)<max((a0[1]-a0[0]),1e-9)
            pref=formula_rows(k,rows)
            margin={'机身平移/X+':'rB','L足参考点/X-':'rL','机身旋转对数/Z+':'−κ',
                    '机身旋转对数/X+':'−ℓ','机身旋转对数/X-':'+ℓ'}
            assert set(margin).issubset({x['key'] for x in pref})
            for x in pref:
                if x['key'] in margin:
                    x['metric_sign']=margin[x['key']]
            table('B_六查询两资源.csv',query_rows)
            table('B_六输入角行程资源.csv',ips)
            table('B_十二轴带符号及绝对量.csv',axs)
            table('B_413行前缀与越窗判据.csv',pref)
            dump('B_净量资源与前缀证书.json',dict(
                proof=fproof,ids=[f'B{i:02d}' for i in range(1,7)],
                direct_witness=dict(case='上轮B02/D2',u=u,values_from_named_archive=witness['metrics_enclosure'],
                   nominal_pointwise=vals,source_exact_shape=witness['exact_input_affine_intervals'],attaining_free_coords=witness['attaining_free_coords'],
                   direct_H_scope='本次不设有限尺度或出新物理目标'),
                stage_formula={'gross_drop':'Σmax(a_i,0)','gross_lift':'Σmax(−a_i,0)','net':'A=Σa_i=gross_drop−gross_lift',
                    'ratios':'[Σa_i,Σb_i,ΣrB_i,ΣrL_i,Σκ_i]/A；A^->0才定义','point_line':'同一个真系数 L 给出 L(u)=ΣL(v_i)/A',
                    'roll':'σ_net=max(0,Σℓ_i,−Σℓ_i)/A；两侧正消耗分别 Σmax(0,±ℓ_i)，另记累计 |ℓ_i|',
                    'yaw':'κ_net=Σκ_i/A；偏航正侧累计 max(κ_i,0) 逐段相加，不用净值替代','prefix':'P_j(k)=Σ_{i≤k}d_j(v_i)，m_j+εP_j(k)；标记首个失败前缀及物理键',
                    'zero_stage':'仅为退化边界，不充当等高/升足的正长度见证',
                    'counterexample_pattern':'若d₁<0而d₁+d₂>0，净恢复仍允许内层先耗尽；若ε(−d₁)>m且误差后仍成立即标首段越窗。'},
                untouched='前缀行全部给符号或有效上界。无新两阶段向量，不能数值排名首个受限物理窗。曾封存有限步额度不转入。'))
            dump('B_使用的源复核.json',io.finish())
