"""Independently check final rational certificates and complete physics-row counts."""
from audit_domains import *
from fractions import Fraction as F
from collections import Counter

def main():
    b=j(OUT/'B_完整查询与十二轴证书.json')
    c=j(OUT/'C_全域分片尺度.json')
    a=j(OUT/'A_Q1速度和三域.json')
    q=j(OUT/'执行与输入终检.json')
    assert len(b)==33 and len(c['tiles'])==192
    proof_vertices=0
    def lin(aff,v):
        return aff[0]+sum(u*x for u,x in zip(aff[1:],v))
    for case in b:
        if case['case']['id']=='B12':continue
        for cert in case['certificates']:
            S=[[F(y) for y in row] for key,row in cert['halfplanes']]
            M=[[F(y) for y in v] for v in cert['vertices']]
            coeffs=[[F(x) for x in cert[key]] for key in ('objective_lower_coeff','objective_upper_coeff')]
            assert all(len(v)==cert['dimension'] and all(-1<=x<=1 for x in v) for v in M)
            for vertex in M:
                assert all(lin(r,vertex)>=0 for r in S)
                assert lin(coeffs[0],vertex)<=lin(coeffs[1],vertex)
                proof_vertices+=1
        if case.get('nominal_witness_u') is not None:
            assert len(case['all_axis_rates_rad_per_mm'])==12 and len(case['physical_rates24'])==24
            assert np.max(np.abs(case['nominal_witness_u'])-np.array(a['input_caps']))<1e-12
            x=case['case']
            m=case['metrics_enclosure']
            assert m['rB'][0]>=x['tB']-1e-9 and m['rL'][0]>=x['tL']-1e-9
            if x['roll']>0:
                assert max(-m['roll'][0],m['roll'][1])<=x['roll']+1e-9
            elif x['roll']==0:
                assert max(abs(v) for v in m['roll'])<=1e-10+1e-12
            if x.get('k_limit') is not None:
                assert m['k'][1]<=x['k_limit']+1e-9
    C=Counter((t['domain'],t['index']) for t in c['tiles'])
    assert len(C)==192 and max(C.values())==1
    assert all(t['delta_H_lower_mm']>=0 for t in c['tiles'])
    assert len(q['algebra']['B_activity_attempts'])==3
    assert q['algebra']['C_feature_attempts_total']==82144 and q['algebra']['C_total_rows']==190393
    assert (OUT/'求解调用.jsonl').stat().st_size==0
    out('独立交付核验.json',dict(rational_vertices_rechecked=proof_vertices,threshold_certs=len(b),domains_per_C=64,
               physical_solutions=0,scope='有理顶点约束逐项回代、见证边际复核、尺度行数和调用账。全域覆盖另由裁剪定理与每步活动边逻辑给证。'))
    print(proof_vertices)

if __name__=='__main__':
    main()
