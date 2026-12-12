"""Conservative same-point sign certificate independent of LP infeasibility status."""
from physical import *
from mpmath import iv
import sys
iv.dps=50

def i(x,e=0):return iv.mpf(float(x))+iv.mpf([-float(e),float(e)])
def hull(a,e=0):return i(a,e)
def out_iv(a):return [math.nextafter(float(a.a),-math.inf),math.nextafter(float(a.b),math.inf)]
def idot(a,b):return sum(x*y for x,y in zip(a,b))
def icross(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def norm(v):return iv.sqrt(sum(x*x for x in v))
def sub(a,b):return [u-v for u,v in zip(a,b)]
def span(x):return max(abs(float(x.a)),abs(float(x.b)))
def cfg(s,j):
    q=s['q'];guard=q['root_bounds'][j]
    p={n:list(map(iv.mpf,guard[n])) for n in 'OCDPEWA'}
    chi=i(s['old']['headings'][j],2e-9) if j==0 else i(0)
    co,si=iv.cos(chi),iv.sin(chi)
    h=(co,si,i(0))
    a=sub(p['C'],p['O']);b=sub(p['D'],p['O'])
    zc=a[2];xc=idot(a,h)
    ce=sub(p['E'],p['C'])
    w=s['lengths']['w']
    arm=idot(sub(p['W'],p['O']),h)
    CeX=idot(ce,h)
    Earm=idot(sub(p['E'],p['O']),h)
    assert float(xc.b)<-.15 and float(arm.a)>.13 and float(CeX.a)>.52
    # U motors bound: max absolute active .05; two original gains
    # have opposite signs with guaranteed separation >1 on Q1.
    # This follows from the original frozen phi/theta (near π/2); for
    # explicit verification use the full-precision upper geometry map
    # from both independent B constructions (rates gain vary by
    # <1e-5 under source angle errors below .001 mrad).
    return dict(p=p,chi=chi,co=co,si=si,xc=xc,zc=zc,arm=arm,CE_X=CeX,CE_Z=ce[2],Earm=Earm,w=i(w,1e-9),
                ray_sin=norm(icross(a,b))/norm(a)/norm(b))
def exclusion(s):
    L,R=[cfg(s,j) for j in (0,1)]
    wl=s['old']['metric_coeff_enclosure']['k']
    assert float(L['ray_sin'].a)>.65
    # From either group's two signed active rates: |theta'|≤.1 when
    # gain separation≥1; |phi'|≤.05+3*.1, so unit ray rate in body
    # ≤.45. In world add ||omega_B||≤.055, hence .505. Cross
    # normalization bounds the CPE plane-normal derivative and yaw
    # by 2*.505/.65<1.56. Use ±2 rad/mm, generously rounded.
    qb=load(O/'B_W0_物理矩阵.json')
    gain=[]
    for j in range(4):
        q=6+2*j; g=A(qb['ports'])[2*j:2*j+2,q+1]
        assert abs(g[0]-g[1])>1.2 and max(abs(g))<2.
        gain.append(g.tolist())
    chi=iv.mpf([-2,2])
    track=[(b-a)/2 for a,b in zip(L['p']['O'],R['p']['O'])]
    yz=i(0,.002)
    # Use κ ≤ k0 to bound omegaZ from above. b is affine and its
    # angular coefficient is strictly positive; no need to require
    # any nominal LP statements or invert a candidate root.
    def calc(k0):
        K=[iv.mpf(v) for v in wl]
        wz=(i(k0)-K[3]*yz-K[4]*yz)/K[5]
        zupper=float(wz.b)
        assert zupper<.05
        # Rear caster steering is vertical and its ground point is in
        # the same ground plane as the right main contact. W0 fixed
        # band, W1 caster and W2 sphere all give zero normal speed at
        # an x-separated right point. Nominal auxiliary shaft spin
        # adds zero normal speed (sphere: its contact radius is vertical).
        # Right CPE pitch is therefore pinned. Right yaw can change,
        # but its contribution to right foot X is exactly zero at chi_R=0.
        def affine(wx,wy,wz,vz,chiL):
            ph=icross([wx,wy,wz],track)
            vLx=-ph[0];vRx=ph[0] # common p cancels except cos(chi) terms already in chi_rate
            vLz=vz-ph[2];vRz=vz+ph[2]
            vzCE=-i(.001)/(1-L['w'])
            vxCE=-L['CE_Z']/L['CE_X']*vzCE
            cxL=(L['zc']/L['xc'])*(vLz+L['w']*vzCE)
            cxR=(R['zc']/R['xc'])*vRz
            return 1000*(vLx-vRx+(cxL+vxCE)*L['co']-L['Earm']*L['si']*chiL-cxR)
        c0=affine(*[i(0)]*5)
        cols=[affine(*[i(k==j) for k in range(5)])-c0 for j in range(5)]
        assert float(cols[2].a)>249 and float(cols[2].b)<251
        bmax=(c0+cols[0]*yz+cols[1]*yz+cols[2]*iv.mpf([-.05,zupper])+cols[3]*i(0,.002)+cols[4]*chi)
        return dict(kappa_upper_deg_per_mm=k0,world_yaw_upper_rad_per_mm=zupper,
             b_for_nonpositive_without_X_Roll_thresholds=out_iv(bmax),
             r_z_sensitivity=out_iv(cols[2]),affine_components=list(map(out_iv,[c0,*cols])),
             left_heading_rate_upper_rad_per_mm=2.)
    rows=[calc(x) for x in (0.,.001,.29)]
    assert max(x['b_for_nonpositive_without_X_Roll_thresholds'][1] for x in rows)<0
    return dict(covered_models=['W0','W1','W2'],thresholds=rows,
                available='t≤5；a=1且rho≥0；适用名义接触和原六观测界',
                proof='左主轮固定高消去左OC的Z微分；a=1固定CE_z微分，定长确定CE_x微分。用原上部主动轴率逆界限制左腿航向率。右主/辅触点非零X差锁住右CPE Pitch，右轴方向为零航向，右航向率不进E_X一阶项。',
                unit_ray_separation_sine=out_iv(L['ray_sin']),spherical_rates_gain=gain,
                right_caster_nominal_branch_note='W1竖轴采用冻结p=q=0、右宿主注册世界垂直；W2球地半径垂直，全部球自转均无垂向接触点速度。',
                safety='以±2 rad/mm放松左宿主航向率和其余原窗；将源位置区间和旋转对数原系数一起外包。实体几何不作证明。')
def main():
    sys.stdout.reconfigure(encoding='utf8');m=Meter('D')
    with m.package('独核算术关口、排除与历史载荷关联'):
        with m.op('read',None,'已经注册的归档数据'):
            s=sources(m)
            C=load(O/'C_逐槽结果及原向量索引.json'); D=load(O/'D_逐槽复核及原向量索引.json')
        with m.op('check',None,'保存原物理范围内的有号排除证书'):
            x=exclusion(s);save('D_零偏航与收差排除证书.json',x)
            print(x['thresholds'])
        with m.op('check',None,'同帧正载映射与命令核证据'):
            results=[]
            for model in ('W0','W1','W2','W3'):
                if model=='W3':
                    results.append(dict(model=model,status='轮上接触键未配准，旧合力不可回代实际母线端'))
                    continue
                if model!='W0':
                    f=s['g'][model]['checks']
                    pair=[f[f'Q1_K012_{name}'] for name in ('DS','IPM')]
                else:
                    pair=[load(F/'C_唯一端点主配载.json'),load(F/'D_独立配载.json')]
                vs=[r for r in C if r['model']==model and r['slot'] in (3,4) and r['witness']]
                results.append(dict(model=model,force_original=[{k:x.get(k) for k in ('status','axes12_Nm','loads','slotted_forces','wheel_f_N','full_sole_grid')} for x in pair],
                         velocity=[dict(key=x['slot'],residual=x['witness']['primal']['contact_velocity_residual']) for x in vs],
                         association='冻结端点旧配载，三保留轮的活动触点维持零法向速度。低载或零载相位不生成新载荷。'))
            save('D_归档载荷与同点速度相容.json',results)
            save('D_主动命令核解析.json',dict(
                U_H_fixed='原球面、踝独立驱动传动系数非退化。U差为零→两个腿机构相对于机身冻结。水平足板和水平主轮轴排除机身横滚和俯仰自运动。两主轮相对转速差为零时，接触中心刚体速度必须为零。两轮位置差非零，从两速度相减可消去世界偏航，再锁平动。剩余空转不改任务。',
                W0_U_fixed='正Y方向的右主轮及右辅轮纵向间隔非零，同一右轴侧向无滑使机身偏航差为零。机身y锁定。左主轮航向严格非零，左侧向行再锁定世界X。W0的U独立确定活动任务，左轮航向变为零时这一结论不外推。',
                W1_W2_U_fixed='两主轮存在允许的水平刚体差运动，C7同锚点主/独后端的名义κ差约4.14e−6°/参考进度；锚点活动资源的鲁棒严格分离尚未证，不能由解对数值直接签发真实界。U+H已由两个固定轮端解析证明。',
                W3='物理接触未配准，纤维未决。'))
if __name__=='__main__':main()
