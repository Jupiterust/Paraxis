from geom_common import *
from active_dummy import guarded
assert P=='B'
with op('read','B 冻结 E0 原轴点与实际依赖初始化'):
    p,r,ve,ctx=recovery()
    write('B_E0_只读接口.json',ve|dict(no_pose=True))
def run(key,kind=None):
    with op('geom',kind or key,hx(BASE/'A_物理键与窗口.json'),parent='A/'+key,branch='冻结O7P7/N16 14mm原支') as token:
        ch=guarded(p,r,ctx,key)
        ch.update(version=ve,elapsed_limit_s=120)
        write('B_'+key+'_主几何.json',j(ch))
        # 原始表写出之后断言或标记技术问题，节点尚未先验被允许。
        if not ch['ref_pass']:print(key,'归档差',ch['ref_difference'])
        else:print(key, 'qR',ch['original_angles'][4:8],'hard',ch['hard_other'],'49',ch['arches']['49']['min_interval'],'51',ch['arches']['51']['min_interval'])
        return j(ch)
try:
    got={}
    keys=['F0','F1']+[f'49-{i}' for i in range(9)]
    for key in keys:
        got[key]=run(key)
        if key=='F0' and (not got[key]['ref_pass'] or got[key]['hard_other']):
            print('F0共用关口失败');break
    eligible=[]
    for k,x in got.items():
        if k.startswith('49-') and x['source_key']['d_mm']>x['position_guard_m']*1000 and x['ref_pass'] and not x['hard_other'] and x['arches']['49']['angle_ok']:
            eligible.append((k,x['source_key']['d_mm'],*x['arches']['49']['min_interval']))
    L=max((x[2] for x in eligible),default=None)
    if L is not None:
        tie=[x for x in eligible if x[3]>=L]
        chosen=min(tie,key=lambda x:x[1])
    else:tie=[];chosen=None
    segs=[]
    for i in range(8):
        sa=got.get(f'49-{i}');sb=got.get(f'49-{i+1}')
        segs.append(dict(segment=[i,i+1],d_mm=[A['kinds'][f'49-{j}']['d_mm'] for j in (i,i+1)],
            evidence='仅样点，区段未决',missing='未建立整段符号根、SDF最近件跨段定义域和有符号导数界，不将两点推成连续区间',
            end_49=[None if s is None else s['arches']['49']['angle_ok'] and not s['hard_other'] for s in (sa,sb)]))
    write('B_49_网格排名及八区段.json',dict(eligible=eligible,tied=tie,selected=chosen,best_lower=L,segments=segs))
finally:save_bound_usage('B_主几何实际输入.json')
