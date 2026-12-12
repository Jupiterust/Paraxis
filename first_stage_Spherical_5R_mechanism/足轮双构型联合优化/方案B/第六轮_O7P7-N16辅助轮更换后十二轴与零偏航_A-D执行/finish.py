from ledger import *
from inputs_a import F,G
from csv import DictWriter
import math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf8')

def tab(name, rows):
    with (O/name).open('w',newline='',encoding='utf-8-sig') as fp:
        w=DictWriter(fp,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()})

def main():
    m=Meter('D')
    with m.package('交付名义与严谨结论分级、文件复验与预算封账'):
        with m.op('check',None,'输入终检、C5有界外包与W0共同域见证'):
            reg=load(O/'A_输入与坐标注册.json')
            for x in reg['files']:
                b=Path(x['path']).read_bytes()
                assert (len(b),sha(b))==(x['bytes'],x['sha256'])
                x['after_sha256']=sha(b)
            save('A_原始输入终检.json',reg['files'])
            card=load(O/'B_W0_物理矩阵.json')
            src=load(O/'B_W0旧域回归.json')
            x=np.array(src['old_F_witness'])
            ux=np.vstack((card['ports'],card['hub']))@x
            amax=float(max(abs(ux)))
            assert amax<.04
            ep=load(O/'D_零偏航与收差排除证书.json')
            z=ep['thresholds'][0]
            old=z['b_for_nonpositive_without_X_Roll_thresholds'][1]
            gain=max(map(abs,z['affine_components'][5]))
            # At t<=2000 active bounds are 20 rad/mm. Per spherical
            # pair the relative ray derivative ≤ (0.09*t+0.055);
            # with sin-fold>.65, left heading rate is bounded by 600.
            assert 2*(.09*2000+.055)/.65<600
            loosen=math.nextafter(old+(600-2)*gain,math.inf)
            assert loosen<0
            save('D_尺度阈值与W0共同域有据对照.json',dict(
              w0_new_C4_certified_interval=src['old_F_interval'],old_witness_in_new_port_cap=ux.tolist(),
              max_nominal_port_rad_per_mm=amax,nominal_port_margin_rad_per_mm=.05-amax,
              used_proof='新共同域W0同一K012，只有增加十四端口上限；同源旧最优下界仍有效，旧确定内域见证各端口均严格有余量。',
              W0_C5='旧B11在原观测盒已排除，放大十四端口不解除原观测。',
              W1_W2_C5_lower_t=2000.,possible_b_upper_t_le_2000_mm_per_mm=loosen,
              W1_W2_C5_upper_evidence='约81218.6是名义LP近奇异解，输入和收差贴界，原几何误差下的鲁棒上界尚未证。',
              C2_rule='在原 Roll/Pitch 两轴输入盒，ωz=0推出 |κ|<0.001°/mm，适用已有κ≤0.29排除证书。'))
            rows=[]
            for model in ('W0','W1','W2','W3'):
                if model=='W3':continue
                p=load(O/f'B_{model}_物理矩阵.json')
                for j,v in enumerate(p['axis_cards']):
                    z=v.copy()
                    z.update(model=model,order=j+1,
                       main_row_j=j+1,independent_row_j=j+1,
                       registered_cad_pose='历史CAD轴从同源数学几何变换配准，Q1冻结模型不作为实物限位证据',
                       source_fingerprint=p['source_refs']['P0_02_关节安装面与质量.json' if '.G' in z['axis'] else 'B_冻结种子杆长与分支.csv'])
                    rows.append(z)
            tab('B_十二轴来源与物理正向.csv',rows)
        with m.op('check',None,'槽逐一证据与累计额度'):
            result=[]
            c=load(O/'C_逐槽结果及原向量索引.json');d=load(O/'D_逐槽复核及原向量索引.json')
            cmap={(x['model'],x['slot']):x for x in c}
            dmap={(x['model'],x['C_query']):x for x in d}
            for model in ('W0','W1','W2','W3'):
                for slot in range(1,9):
                    w=cmap.get((model,slot)); y=dmap.get((model,slot))
                    nominal=w['witness'] if w else None
                    if model=='W3': verdict='未执行；右滚子两母线端点与同帧力槽缺证'
                    elif slot in (1,2,6):verdict='原窗下排除；见独立有号界'
                    elif slot==3:verdict='κ≤0.29°/mm排除；上方LP最优值为名义见证'
                    elif slot==4:verdict='新共同域有据区间' if model=='W0' else '可回代名义方向；严格收益及有据最优上界未决'
                    elif slot==5:verdict='全部t在原观测域排除' if model=='W0' else 't≤2000排除；名义大t的严格零见证和上界未决'
                    elif slot==7:verdict='U确定任务（冻结接触模型）' if model=='W0' else '锚点名义双解有差；受边界误差影响，严格反例未决'
                    else:verdict='U+H按解析闭环核确定任务，空中／自由球自旋无任务分量'
                    result.append(dict(model=model,C_slot=slot,main_status=w['status'] if w else None,D_status=y['status'] if y else None,
                         nominal_objective=nominal['objective'] if nominal else None,nominal_dual_lower=nominal['nominal_dual_lower'] if nominal else None,
                         evidence=verdict))
            tab('C-D_逐轮型查询及证据裁定.csv',result)
    e=events(); budgets={}
    for p in 'ABCD':
        zeros=[x for x in e if x['pack']==p and x['event']=='start' and x['category'] in ('physical','cad','load','pose')]
        assert not zeros
        nums=Counter(x['category'] for x in e if x['pack']==p and x['event']=='start')
        budgets[p]=dict(seconds=sum(x['elapsed_s'] for x in e if x['pack']==p and x['event']=='pack_end'),counts=dict(nums))
        assert budgets[p]['seconds']<=TIME[p]
    assert budgets['C']['counts']['lp']==24 and budgets['D']['counts']['lp']==12
    assert budgets['B']['counts']['svd']==12 and budgets['D']['counts']['svd']==6
    failures=[x for x in e if x.get('event') in ('pack_end','end') and x.get('status') not in ('ok','success')]
    save('执行计数与分包时钟.json',dict(task_sha=SHA,starting=12485,added_LP=36,cumulative=12521,remaining=11479,
          frozen_prior_allowance=18,original_certificate=1,promotions=0,additional_poses=0,CAD_calls=0,new_static_loads=0,
          packages=budgets,abnormal_events=failures,zero_budget_rejections=[x for x in e if x['event']=='reject'],
          diagnostic='保留空数据测试失败/重试、辅助排除算术的首轮保守假设不满足及修正，不重跑LP。'))
    print(budgets)
if __name__=='__main__':main()
