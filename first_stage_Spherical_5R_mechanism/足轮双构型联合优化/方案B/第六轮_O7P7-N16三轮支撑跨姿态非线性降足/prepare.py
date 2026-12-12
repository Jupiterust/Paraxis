from inputs import *
import sys
sys.stdout.reconfigure(encoding='utf8')
m=Meter()
assert json.loads((OUT/'A_计量启动验收.json').read_text('utf8'))['passed']
with m.pack('A','A包依赖回读与全精度快照'):
    with m.op('read','签批附录、归档映射和源阈值'):
        inp,q,w,j,aa,ref,rec,geom,rows,b11=collect(m)
        snap=dict(q=q,w=w,j={k:j[k] for k in ('key','body','body_world_ref_m','feet_world_m','window','end_wheels','proof','model_points','root_bounds','contacts','N16_proxies','target_quantities','material')},
                  aa={k:aa[k] for k in ('key','limits','original_limits_source')},
                  ref={k:ref[k] for k in ('Q_pose_reference','Q_sole_ref')},
                  rec={k:rec[k] for k in ('heading_rad','body_log_deg')},geom=geom,rows=rows,b11=b11)
        pjson(OUT/'A_同源映射快照.json',snap)
        pjson(OUT/'A_实际输入指纹.json',list(inp.files.values()))
        for k,q0 in [('u',w['nominal_witness_u']),('k',q['metric_coeff']),('limits',aa['limits']),('geom',geom),('log',rec['body_log_deg'])]:
            print(k,q0)
