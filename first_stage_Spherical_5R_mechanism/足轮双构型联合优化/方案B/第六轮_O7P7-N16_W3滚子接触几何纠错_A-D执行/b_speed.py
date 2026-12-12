from meter import *
from w3_matrix import *
import inspect
r=read(O/'A_授权及冻结源原件.json')['index']; g=read(O/'A_接触关口.json')
d=read(O/'A_同帧源数据.json')
def reg(k):
 p=Path(r[k]['path']);assert digest(p)==r[k]['sha256'];return read(p)
j=reg('B_W0_物理矩阵.json'); dd=reg('D_W0_独立任务与速度核验.json')['physical_rows']
so=reg('D_尺度阈值与W0共同域有据对照.json')
sha=digest(O/'A_接触关口.json')
def arr(x):
 if isinstance(x,dict):return {k:arr(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [arr(v) for v in x]
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 return x
def out(k,x):write(k,arr(x))
p0=a(g['mid_mm'])/1000;e=a(g['e']);Z=a([0,0,1.]);roll=a(g['a_r']);hub=a(g['a_h'])
def main():
 assert g['pass_A']
 with op('explicit','B1',sha):
    b=build(j,j,g)
    combos=[b['E'],np.vstack((b['E'],b['U'])),np.vstack((b['E'],b['U'],b['H']))]
    results=[sv_kernel(x,b['scale'],lambda:op('decomposition','B1',sha)) for x in combos]
    K,rank,sp,rows=results[0]
    ent={k:v for k,v in b.items() if k!='V'}
    ent.update(K=K,rank=rank,singular=sp,row_scale=rows,air_gauge_index=21,
     world_diagnostic=dict(plot_axes='世界 XYZ', rates='m/mm 对 rad/mm',
     phase_W3=g['W3_roller_eta'],source_W0_phase=g['math_original_W0_phase']),
     tasks=['正降足','rho 收差','X_body','X_rel','kappa','roll','omega_z_deg'],
     contact_row_keys=j['ek'][:14]+[f'W3/R/roller0/{s}/{v}' for s in ('-10','+10') for v in 'xyz'],
     controls=[dict(rank=x[1],null=x[0],singular=x[2],task=b['task']@x[0],obs=b['obs']@x[0]) for x in results[1:]],
     phase_reference='Q1_K012 (W3 eta=0); derivatives only',axis_cards=j['axis_cards'])
    assert mx(b['E']@K)<1e-12
    out('B1_纠正W3物理矩阵.json',ent)
 with op('explicit','B2',sha):
    z=build(j,dd,g,True)
    Aeq=a([[.5,.5],[-.5,1.5]])
    Old=np.einsum('ab,bcd->acd',Aeq,z['old'])
    aff=mx(Old-z['end']); pos=mx(Aeq@a(g['old_ends_mm'])-a(g['ends_mm']))
    wh=np.stack([z['end'][i,2,:] for i in [0,1]])
    hp=wh.mean(0);diff=wh[1]-wh[0];Ref=z['W']
    delta=p0-Ref
    d_main_joint=Z@(-S(delta))
    zkey=z['E'][12]
    camber=z['rim'][2] if False else j['ek'][13]
    # The right wheel axis is horizontal -Y. The right main actual two
    # rims differ along Y, hence roll is zero. With auxiliary center directly
    # above the midpoint, both auxiliary passive speeds have zero normal
    # component there. Midpoint minus right main center normal is pure pitch.
    coef_pitch=d_main_joint[1]
    hs=np.stack([np.cross(hub,p/1000-a(g['S_mm'])/1000) for p in a(g['ends_mm'])])
    rs=np.stack([np.cross(roll,p/1000-a(g['C_mm'])/1000) for p in a(g['ends_mm'])])
    assert abs(coef_pitch)>.37 and abs(delta[1])<1e-12
    assert mx(hp-zkey-d_main_joint@z['omega'])<1e-13
    assert abs(hs[:,2].mean())<1e-15 and mx(rs[:,2])<1e-15
    assert abs(hs[1,2]-hs[0,2])>.017
    assert aff<1e-12 and pos<1e-9
    assert max(mx(b[k]-z[k]) for k in ('E','U','H','obs','task','rim'))<1e-10
    # Necessary linear identities in W3. Referencing the main center,
    # after omega_R=0 only the longitudinal main rolling velocity remains;
    # the auxiliary roller relative velocity has nonzero lateral component.
    no_motion=np.vstack((z['omega'],np.eye(25)[[22,23,24]],z['VA']))
    k2,rank2,sv2,row_scale=sv_kernel(z['E'],z['scale'],lambda:op('decomposition','B2',sha))
    assert mx(no_motion@k2)<1e-12
    w0=lift(j['eq'])
    assert mx(w0@k2)<1e-12
    assert abs(e[0])>.86 and abs(e[1])>.49
    bound=d['B11']['thresholds'][-1]
    # Source guard has right Y fixed by the mathematical branch; robust
    # X separation survives A's archived root coordinate enclosures.
    rb=d['mechanics']['root_bounds'][1]
    Xgap=[rb['W'][0][0]-rb['A'][0][1],rb['W'][0][1]-rb['A'][0][0]]
    assert Xgap[0]>.37 and bound['b_for_nonpositive_without_X_Roll_thresholds'][1]<0
    ctl=['上下部闭环、两腿、四踝曲柄轴与转角原支，十五公斤基准及世界楼面继承原档。',
         '原六观测、14 端口和任务系数逐行对照一致；a、rho、kappa 与 world omegaZ 保持独立。',
         'WM-R 轮轴沿世界−Y，双轮缘零法向锁横滚；四条原主轮几何行保留。',
         '两端平均消去轮毂法向项；滚子法向项两端皆零；与右主轮相差超过 373 mm，右 CPE Pitch 消去。',
         '两端相减再用固定 camber/pitch 得右辅轮毂自转为零，水平差得右 CPE 偏航为零。',
         '右主轮中心无侧滑，滚子自转在中点有非零侧向项，故滚子自转和右主轮毂自转也为零。',
         '右 CPE 刚体瞬时静止。纠正 W3 活动速度域嵌入 W0，同一任务与端口限额，W0 反向包含未证。',
         '旧 B11 的姿态、足位、原旋转对数与区间输入继续有效；W3 仅代入较强右宿主限制。']
    out('B2_独立速度与旧证书逐项.json',dict(E=z['E'],U=z['U'],H=z['H'],obs=z['obs'],task=z['task'],rim=z['rim'],
        K=k2,rank=rank2,singular=sv2,row_scale=row_scale,old_rows=z['old'],zero_air=21,
        affine=Aeq,affine_det=1,affine_end_velocity_m_per_mm=aff,old_new_point_error_mm=pos,
        normal_rows=wh,normal_mid=hp,normal_diff=diff,mid_minus_main_normal_pitch=coef_pitch,world_R_main=Wref(Ref),
        hub_endpoint_normal=hs[:,2],roller_endpoint_normal=rs[:,2],longitudinal_separation_m=Xgap,
        right_stationary_nominal_residual=mx(no_motion@k2),w0_inclusion_nominal_residual=mx(w0@k2),
        command_identity='U固定时四组双上关节及两组N16独立，足板水平和同点闭环保留；W3右CPE静止锁定机身刚体速度。空中左辅轮自转不进入任务。',
        W0=so,proof_steps=ctl,B11=d['B11'],strict_certificate=True))
 print('B velocity',rank,rank2,aff,'W0 inclusion',mx(w0@k2), 'nulls',[i[0].shape[1] for i in results])
def Wref(v):return dict(center_world_m=v)
main()