"""Finish the one release using the cached unique direction and prior minors."""
from stop_certificate import *
from contextlib import suppress
from types import SimpleNamespace
import time

def check_watchdog(m):
    # Dummy exercise, isolated ledger, still timed in the main A clock.
    # Deliberately time a busy pure-read loop, never a model callback.
    test=OUT/'A_空输入看门狗验证.jsonl'
    old=TIME['A']
    with m.op('watchdog_test','仅空输入，独立看门狗超时及异常成对封账'):
        try:
            TIME['A']=.05
            t=Meter(test)
            with t.pack('A','空输入预期超时'):
                with t.op('dummy','空输入不调模型'):
                    while True:
                        time.perf_counter_ns()
        except (KeyboardInterrupt,TimeoutError):
            pass
        finally:
            TIME['A']=old
        r=Meter(test)
        assert len(r.e)==4 and r.e[-1]['event']=='pack_interrupt'
        assert r.e[-2]['event']=='interrupt' and r.ns['A']>0
        pjson(OUT/'A_空输入看门狗验收.json',dict(passed=True,seconds=r.ns['A']/1e9,physical_called=0,
            mode='仅验算中断/关账。生产 A 的实际分包秒数单独累积。'))

def main():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter()
    assert m.count['A','minor']==15 and m.count['A','independent']==1 and m.count['A','release']==0
    with m.pack('A','一次配对放行及签批停点裁定'):
        check_watchdog(m)
        with m.op('release','A卡净任务、允许资源与净横滚判定',cap=1,emit_count=1):
            raw=(OUT/'A_同源映射快照.json').read_bytes();s=json.loads(raw)
            m.cache('A_同源映射快照.json',digest(raw))
            gx=(OUT/'gradient_readback.json').read_bytes();z=json.loads(gx)
            m.cache('gradient_readback.json / original console',digest(gx))
            g=dict(state=make_state(s),u=checked_input(s),v=[iv.mpf(x) for x in z['v']],cost_delta=iv.mpf(z['cost_delta']))
            g['prefix']=fields(g['state'],g['v'],'已完成唯一方向的标量回读')
            # Prior scalar pass terminated on strict floating equality,
            # after all 15 minors and the non-overlapping winning pair
            # assertion. Reuse pair identity. Never evaluate minor #16.
            choice=dict(columns=[2,5],verified_dominant=True,source='stop_certificate.select 已完成15/15，胜出与误差间离断言通过。原值未随该次中断落盘；不补算。')
            front=windows(s,g)
            result=interval_roll(s,g,front,choice)
            u=g['u']; pre=front['before']; h=v(.1)
            qi=s['q']['metric_coeff_enclosure']
            K=[iv.mpf(x) for x in qi['k']]
            # Recover a nominal first-order task correction without
            # recalculating any 2-column minor: exploit a_g and b_y
            # via interval Gaussian elimination. This is an auxiliary
            # scalar cost illustration only, and does not certify matched
            # finite tasks. The global Roll exclusion does not use it.
            remain_T4=h*CAP[4]-abs(pre[4])
            clip4= -remain_T4
            pre4=pre[4]
            uncorrected=[h*x+y for x,y in zip(u,pre)]
            uncorrected[4]=clip4+pre4
            a,b=([iv.mpf(x) for x in qi[vv]] for vv in ('a','b'))
            stay=(0,1,3,4)
            ra=h-sum(a[i]*uncorrected[i] for i in stay)
            rb=h*iv.mpf(s['q']['b_fixed'])-sum(b[i]*uncorrected[i] for i in stay)
            b_pivot=b[5]-b[2]*(a[5]/a[2])
            assert float(b_pivot.a)>0
            yaw=(rb-b[2]*(ra/a[2]))/b_pivot
            gamma=(ra-a[5]*yaw)/a[2]
            uncorrected[2]=gamma;uncorrected[5]=yaw
            pred=dict(
              prefix_first_order_yaw_deg=bounds(dot(K,pre)),
              prefix_linear_absolute_input=list(map(bounds,map(abs,pre))),
              conditional_late_omega_Y_rad=bounds(clip4),
              conditional_late_omega_X_rad=bounds(u[3]*h),
              conditional_late_world_X_Z_mm=[bounds(h*u[0]),bounds(h*u[1])],
              fixed_input_posture_gradient_effect_deg_per_mm=bounds(g['cost_delta']*front['delta']),
              matched_linear_u_integrals=array(uncorrected),
              scale_gap_on_yaw_deg=bounds(dot(K,[p-h*q for p,q in zip(uncorrected,u)])),
              note='用同点固定等式消元，表中为单一生成规则的一阶成本账；不可解释为共同任务有限净收益。资源耗用及原旋转对数非线性独立覆盖于正式Roll拒绝证书。')
            card=dict(status='A停点，唯一P配对净横滚不相容',decision='关闭D1、P0、P1；签批只在A卡通过后开放D1。',
                locked_task_sha256=SHA,Q1=s['q']['key'],s=17/1024,contact='K012',constraint_rims='双轮缘活动行、右辅轮四点同轴相位及两足水平。',
                branch=s['q']['branches'],sealed=12,cumulative=12377,original_certificate=1,promotions=0,
                zero_calls=dict(A=0,B=0,C=0,D=0),physical_goals=0,h_mm=.1,a_tolerance_mm=1e-5,b_tolerance_mm=3e-5,
                rho=s['q']['b_fixed'],requested_min_X_restore_mm=.06,signed_cap=CAP,
                archived_D2_B02=dict(witness=s['w']['nominal_witness_u'],metrics=s['w']['metrics_enclosure'],kappa_bounds=s['w']['range'],
                    angle_rates_12_rad=s['w']['all_axis_rates_rad_per_mm'],active_input='world omega_Y = −0.002 rad/mm'),
                floor_support=dict(phases=s['q']['phases'],heading=s['q']['headings'],wheels=s['q']['wheels'],static=s['q']['Q1_static']),
                physical_gates=s['aa']['limits'],selected_pair=choice,gradient=z,actual_prefix_scale_mm=front['delta'],
                first_active_positive_ratio_rows=front['ranked'][:8],tight_scope='δ 由0.10h而不是窗行控制',
                exact_equal_height='固定T=tanγ cosχ，γ连续补偿；没有执行P0。Q1左主轮OC负根与侧滑枢轴非零；原未分离实体接口不升级。',
                possible_costs='K_D、K调、K降、K_P、G 的实际有限值无证。上游灵敏度和名义匹配账只给本轮同点量。',
                roll_exclusion=result,first_order_cost_book=pred)
            csvout(OUT/'A_原窗预留与限步.csv',front['rows'])
            pjson(OUT/'A_配对放行卡与停点.json',card)
            print(json.dumps(dict(delta=front['delta'],tight=front['ranked'][:3],roll=result,first_order=pred),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
