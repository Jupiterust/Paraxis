from geom_common import *
def guarded(p,r,ctx,key):
    frozen=ar(A['kinds'][key]['sole'])
    st=r.state_general(ctx,ar(A['pose']),frozen)
    if st is None:raise RuntimeError('该签批目标原支不能闭式恢复 '+key)
    fc=p.m.foot_geometry(st,ctx[-1],True)
    ch=check(p,r,ctx,key,st,fc)
    ch['cache_sha']=final_pkl(P,key,st,fc)
    return ch
