"""Execute the three zero-solver packages in approved order."""
from h_table import h_table
from c_proxy import *
from b_boundary import deliver,query
from c_error import check_error

def main():
    sys.stdout.reconfigure(encoding='utf-8')
    e=fit()
    # B starts with the affine-only constraints. C supplies H as a separate
    # non-affine predicate and its revision extends, rather than changes, B.
    first=query(e['fit'],{},.57,.57,None,None)
    assert first['status']=='最小值取到，数值外包'
    save('B_无尺度约束的解析入口见证.json',first)
    g,items=sensitive(e)
    save('C_误差传播.json',check_error(e,items))
    save('C_重点件对与同源导数.json',items)
    tab('C_代理可替换键与消耗率.csv',[
         {k:item[k] for k in ('row','side','rod','source_index','obstacle','samples_possibly_active',
          'math_distance_mm','registered_margin_lower_mm','prior_lipschitz_correction_mm','other_radius_mm',
          'correction_derivative_mm','approach_affine_coeff_bounds','entity_gap','exact_zero')} for item in items])
    h=h_table(e,g)
    d=deliver(e['fit'],h)
    out=e['r'].finish()
    save('执行与输入终检.json',dict(scope='唯一Q1，已完成A/B/C',signed_SHA256=TASK_SHA,input_files=out,
         previous=12377,current=12377,packs=dict(A=0,B=0,C=0),frozen_previous_remaining=12,
         new_physical_poses=0,finite_targets=0,new_explicit_geometry_trials=0,nonlinear_closure_root=0,
         optimizer=0,load_resolve=0,strict_boxes=0,finite_difference_probes=0,original_certificate=1,promotions=0,
         evidence='闭矩形内的同点效率关系及已列代理界，实体净距和有限步未评估'))
    (OUT/'求解调用.jsonl').write_text('',encoding='utf8')
    print('inputs',len(out),'rows',h['rows'],'proxy swaps',h['replacements'])
    for v in d:
        print(v['threshold'],v['status'],v.get('kappa_bounds'),v.get('feasible_upper_parameter'))
    print('H:',h['full_old_H'],h['full_new_H'],h['min_delta_H'],h['max_delta_H'])
if __name__=='__main__':
    main()
