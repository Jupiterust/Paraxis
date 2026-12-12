"""Read-only final evidence and post-run fingerprint checks."""
from inputs import *
from collections import Counter
import csv,sys

def main():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter()
    with m.pack('A','A停点后的原件、物理额度与交付终检'):
        src=json.loads((OUT/'A_实际输入指纹.json').read_text('utf8'))
        cut=json.loads((OUT/'A_配对放行卡与停点.json').read_text('utf8'))
        snap=json.loads((OUT/'A_同源映射快照.json').read_text('utf8'))
        with m.op('read','历史门限来源路径、角色、物理原值关联'):
            manifest=Input(m)
            for row in src:
                p=Path(row['path'])
                manifest.set(p,row['size'],row['sha256'],'A首次核验缓存')
                b=p.read_bytes(); d=digest(b)
                assert d==row['sha256'] and len(b)==row['size']
                row['after_sha256']=d
            for r in json.loads((P/'A_原件与八行勘误.json').read_text('utf8'))['items']:
                manifest.set(Path(r['path']),r['bytes'],r['sha256'],'已核上一专项原指纹')
            source=Path(snap['aa']['original_limits_source'])
            origin=manifest.txt(source,'原物理约束版本及门限定义')
            appendix=[]
            for i,line in enumerate(origin.splitlines(),1):
                if any(x in line for x in ('摩擦','法向','载荷','力矩','门限','容差','误差','穿透','零隙','5×','10⁻','10^-','µ','μ')):
                    appendix.append(dict(line=i,text=line))
            pjson(OUT/'A_原验收门限与版本.json',dict(source=str(source),threshold_source_lines=appendix,
                  old_hard_acceptance=snap['aa']['limits'],left_wheels=cut['floor_support']['wheels'],
                  proof_scope='只登记原口径，原有效工况不扩展，因Roll不相容而无任何新待验目标。'))
            for row in manifest.finish():
                if row['path'] not in {r['path'] for r in src}:
                    row['after_sha256']=row.pop('post_sha256')
                    src.append(row)
            pjson(OUT/'A_原件终检与传递依赖.json',src)
        with m.op('report_audit','停点一致性和可复核的15组系数列输入'):
            assert len({x['path'] for x in src})==len(src)
            assert sum('签批附录' in x['uses'] for x in src)==10
            assert cut['zero_calls']==dict(A=0,B=0,C=0,D=0) and cut['physical_goals']==0
            r=cut['roll_exclusion']
            assert r['roll_consumption_excess_lower_deg']>.000498 and r['final_signed_log_Roll_change_deg'][1]<-.001
            assert m.count['A','release']==1 and m.count['A','independent']==1 and m.count['A','minor']==15
            spans=snap['q']['metric_coeff_enclosure']
            minor_log=[x for x in m.e if x.get('category')=='minor' and x['event']=='start']
            out=[]
            names=['p','z','gamma','omega_X','omega_Y','omega_Z']
            for x in minor_log:
                a,b=map(int,x['key'].split('/'))
                cap=cut['signed_cap']
                out.append(dict(reservation_seq=x['seq'],column_labels=[names[a],names[b]],column_indices=[a,b],
                             normalized_caps=[cap[a],cap[b]],a_coefficient_interval_inputs=[spans['a'][a],spans['a'][b]],
                             b_coefficient_interval_inputs=[spans['b'][a],spans['b'][b]],matching_pair=[a,b]==[2,5],early_run='乘子原值未落盘'))
            pjson(OUT/'A_15组子式原输入及执行索引.json',out)
            for r0 in m.e:
                assert r0.get('category')!='physical' or r0['event']=='reject'
    m=Meter()
    events=m.e
    physical=[r for r in events if r.get('category')=='physical' and r['event']=='start']
    assert not physical
    assert all(m.ns[k]==0 for k in 'BCD')
    state=dict(
         task_sha256=SHA,order='先计量并落盘；签批和源读取在A包内；内部控制、失败、中断、重试均保留',
         physical_actual=dict(A=0,B=0,C=0,D=0),configured_physical_after_A_gate=PHYS,
         blocked_test_calls=sum(x['event']=='reject' for x in events),actual_new_poses=0,new_targets=0,
         cumulative='12377/24000',sealed=12,full_model_certificate=1,promotions=0,
         measured_wall_s={k:m.ns[k]/1e9 for k in 'ABCD'},clock_limits_s=TIME,
         operation_counts=[dict(package=p,category=c,used=v) for (p,c),v in m.count.items() if v],
         fail_records=[r for r in events if r['event'] in ('pack_interrupt','interrupt')],
         paired_live_intervals=sum(r['event'] in ('pack_end','pack_interrupt') for r in events),sources=len(src),
         ledger_sha256=digest(m.p.read_bytes()),
         principal_report='三方联合审核报告.md',
         rewind_policy='B/C/D未启动，暂无目标号和几何/一二后端静力子账。主启动时钟没有通过估计替代。')
    pjson(OUT/'执行计数与分包实测时间.json',state)
    (OUT/'实际物理调用.jsonl').touch()
    print(state['measured_wall_s'],state['sources'])

if __name__=='__main__':main()
