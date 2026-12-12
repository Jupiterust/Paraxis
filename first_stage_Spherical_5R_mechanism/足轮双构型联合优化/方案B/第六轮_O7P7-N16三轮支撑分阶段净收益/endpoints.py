"""Read the two historical endpoints in a shared physical input chart."""
from study import *
from mpmath import iv

iv.dps=48

def ivnum(x,e=0.):
    return iv.mpf(float(x))+iv.mpf([-e,e])

def span(x):
    return [math.nextafter(float(x.a),-math.inf),math.nextafter(float(x.b),math.inf)]

def imap(row,u):
    return sum(iv.mpf(v)*ivnum(x) for v,x in zip(row,u))

def pack_c(book):
    with book.pack('C','归档X_End至Q1的六个同输入对照'):
        assert (OUT/'B_净量资源与前缀证书.json').exists()
        io=Inputs(book,jr(OUT/'A_输入清单.json'))
        with book.operation('readonly','历史两端身份、接触原支和输入方向'):
            A=io.j(S/'A_空间矩阵秩与平面回归.json','X_End原空间速度矩阵')
            D=io.j(S/'B_空间方向与效率证据.json','X_End原段起始方向、足板并列点及其误差')
            old=D['comparisons']['等收差且净恢复']
            X=io.j(M/'X_End_B几何.json','首端世界坐标及三轮实际相位')
            Q1=io.j(F/'B_唯一端点四项改善与滚动.json','Q1终端及唯一已验原运动段')
            f=io.j(F/'A_唯一目标与接触键.json','同一全精度固定物理输入')
            ca=io.j(Q/'A_Q1同点核验.json','Q1原终端切向及位置误差')
            at=io.j(P/'A_Q1速度和三域.json','Q1完整映射和协同归档误差')
            win=io.csv(S/'B_逐窗有符号代价.csv','原参考旋转对数正侧窗口')
            u=old['y']
            assert u==f['fixed_full_input'] and len(u)==7 and u[6]==0
            assert A['point']==X['key']==D['point']=='X_End' and Q1['key']==at['key']==KEY
            assert any(x['id']=='K012' for x in A['named_branches']) and Q1['only_mode']==f['only_contact']=='K012'
            assert abs(Q1['lambda_target']-.1)<1e-15 and Q1['arc']['pass_']
            assert at['phases']==Q1['nominal_phases'] and ca['phases']==Q1['nominal_phases']
            assert X['phase']==f['initial_phase'] and at['reference_progress']==f['s']==17/1024
            assert max(abs(ca['old_derivative']['old_physical_24'][k]-u[i]) for i,k in [(3,3),(4,4),(5,5)])<1e-14
        result=[]
        u=u[:6]
        g=at['metric_coeff_enclosure']
        def keep(id,key,unit,pre,post,method,extra=None):
            diff=span(iv.mpf(post)-iv.mpf(pre))
            status='可辨降低' if diff[1]<0 else '可辨增加' if diff[0]>0 else '误差跨零，未决'
            item=dict(key=id,metric=key,unit=unit,X_End=pre,Q1=post,difference_Q1_minus_X_End=diff,
                status=status,formula=method,scope='同一归档首段物理输入；固定世界旋转左乘、原C1参考及K012。')
            if extra:item.update(extra)
            result.append(item)

        with book.operation('endpoint_comparison','C01世界偏航对左髋X系数'):
            hL0=ivnum(A['model'][0]['p']['O'][1],1e-9)-ivnum(X['body'][1],1e-9)
            hL1=iv.mpf(Q1['root_bounds'][0]['O'][1])-ivnum(Q1['body'][1],4e-9)
            keep('C01','世界偏航对左髋X的系数','mm/rad',span(-1000*hL0),span(-1000*hL1),
                 'V_O=V_B+ω×(O−B)，固定其余输入后偏航分量系数为−(O_y−B_y)。')
        with book.operation('endpoint_comparison','C02左轮实际航向及侧滑系数'):
            L,R=Q1['root_bounds'];proof=Q1['proof']
            ch0=0.
            ch1=ca['heading_rad'][0]
            ch=ivnum(ch1,proof['endpoint_chi_source_error_bound']+proof['chi_Taylor_tail_rad']+2e-12)
            c,s=iv.cos(ch),iv.sin(ch)
            dx=iv.mpf(L['W'][0])-iv.mpf(L['O'][0])
            dy=iv.mpf(L['W'][1])-iv.mpf(L['O'][1])
            arm=dx*c+dy*s
            vOx=-hL1
            vOy=iv.mpf(L['O'][0])-iv.mpf(R['O'][0])
            assert float(arm.a)>.13 and max(abs(v) for v in A['basis'][16])<1e-14
            yawcoef=(s*vOx-c*vOy)/arm
            assert span(yawcoef)[0]<=at['closed_basis'][16][5]<=span(yawcoef)[1]
            z_axis=Q1['end_wheels'][0]['axis']
            assert abs(math.atan2(z_axis[0],-z_axis[1])-ch1)<1e-13
            keep('C02','侧向无滑中世界偏航对左主轮航向率的系数','rad/rad',[0.,0.],span(yawcoef),
                 'χ′=(sinχ·V_Ox−cosχ·V_Oy)/[(W−O)·e_heading]；右髋Y固定。首端由 χ=0、两髋X相同得该系数恒为0。',
                 dict(heading_state_rad=dict(X_End=[ch0,ch0],Q1=span(ch)),
                   wheel_axis_Q1=z_axis,phase_X_End=X['phase']['WM-L'],phase_Q1=Q1['nominal_phases']['WM-L'],
                   note='状态角及相位用于配准，不用于宣称窗口效率改善。'))
        with book.operation('endpoint_comparison','C03原参考旋转对数Z正侧偏航消耗'):
            r=next(x for x in win if x['part']=='机身' and x['window']=='旋转对数Z+')
            initial=-float(r['等收差且净恢复_mprime'])
            window_row=json.loads(r['rates_24'])
            assert abs(-math.fsum(v*x for v,x in zip(window_row,old['physical_24']))-initial)<1e-12
            # The first point uses the old archived rotation about the
            # same C1 reference. The largest angular sensitivity of
            # J_l^-1 near that point is bounded by one per radian;
            # the guard below covers 2 nrad of rotation-vector rounding
            # times .02548 rad per lambda plus archived numeric digits.
            g0=ivnum(initial,1e-8)
            qr=imap(g['k'],u)
            keep('C03','旋转对数Z正侧有号消耗','deg/λ',span(g0),span(qr),
                 '用同一世界角速度及各端J_l(log R_rel)^−1。原表m′取负得到消耗；传播首端旋转对数打印及源误差，末端使用完整原系数包络。')
        with book.operation('endpoint_comparison','C04左足整面降足'):
            l=old['foot_face'][0]
            assert l['controlling_low']==l['controlling_high']==list(range(8))
            assert old['a_positive_bound'][0]>0 and max(abs(v) for v in l['roll_pitch_world_rad'])==0
            pre=old['a_positive_bound']
            post=span(imap(g['a'],u))
            assert post[0]>0
            keep('C04','左足整面降足','mm/λ',pre,post,
                 '左足世界Roll、Pitch速度为零，所有材料点及参考点Z率一致。取有号高度变化的负值。')
        with book.operation('endpoint_comparison','C05双足相对纵向收差'):
            keep('C05','双足相对纵向收差','mm/λ',old['b_bound'],span(imap(g['b'],u)),
                 '按同一固定参考及同一绝对值分片取左足X速率减右足X速率。')
        with book.operation('endpoint_comparison','C06两项X留边合计及分项'):
            rb0=span(-ivnum(u[0]))
            rl0=span(iv.mpf(old['S_derivative_bound'])+ivnum(u[0]))
            rb1=span(imap(g['rB'],u))
            rl1=span(imap(g['rL'],u))
            both=span(sum((iv.mpf(a)+iv.mpf(b))*ivnum(x) for a,b,x in zip(g['rB'],g['rL'],u)))
            keep('C06','+X机身与−X左足留边合计','mm/λ',old['S_derivative_bound'],both,
                 '固定参考下各窗口分别取带号行；先列分项再合计。',dict(
                   body_X_positive=dict(X_End=rb0,Q1=rb1,delta=span(iv.mpf(rb1)-iv.mpf(rb0))),
                   left_foot_X_negative=dict(X_End=rl0,Q1=rl1,delta=span(iv.mpf(rl1)-iv.mpf(rl0)))))
        c4=result[3];c5=result[4]
        normal_first=span(iv.mpf(c5['X_End'])/iv.mpf(c4['X_End']))
        normal_last=span(iv.mpf(c5['Q1'])/iv.mpf(c4['Q1']))
        assert len(result)==6
        table('C_历史两端六项同口径对照.csv',result)
        dump('C_历史两端及待证问题.json',dict(source_X_End=X['key'],source_Q1=Q1['key'],s=f['s'],lambda_end=.1,
              common_input=u,units=['mm/λ','mm/λ','rad/λ','rad/λ','rad/λ','rad/λ'],
              input_TwoRot='世界角速度左乘; CPE交点用世界XZ投影角',
              average_rho_mm_per_mm=Q1['ratios']['rho_actual'],historical_segment_proof=Q1['arc']['pass_'],
              endpoint_local_rho=dict(X_End=normal_first,Q1=normal_last),
              order='每段归档局部导数，不与平均效率混同。原已验运动采用同一物理输入，机身Y、轮转向及相位率随约束改变。',
              comparison_rows=result,
              future_question=dict(count=1,pose='任何另审的等高调姿端点，随后使用同一世界六输入、同接触支与同参考',
                   control='固定六输入、单位、各轴资源预算、同收差和两项X阈值，分别用新端点和Q1的局部映射',
                   observable='比较每毫米整面降足的偏航正侧消耗差κ/ a，计入先前调姿前缀成本',
                   expected='待验证假设为净归一化差小于0',
                   falsifier='若误差后净差下界≥0，或前缀窗口、相同资源或同任务的净条件失效，即否定该净收益假设。本轮未生成该端点。'),
              phase_context=dict(X_End=X['phase'],Q1=Q1['nominal_phases']),
              validity='历史原段有滚动接续和两端静力。不同姿态转移、时间域负载与有限新步不属于本轮证据。'))
        dump('C_使用的源复核.json',io.finish())
