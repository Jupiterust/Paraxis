"""M4-B. Offline use only. python -B screen.py E:/Paraxis new_output_dir"""
from pathlib import Path
import sys,csv,json,hashlib,math as m
from collections import defaultdict
root=Path(sys.argv[1]);out=Path(sys.argv[2])
assert __debug__ and not out.exists()
index={r['relative_path']:r['sha256'] for r in map(json.loads,(root/'Paraxis_KB/index/evidence.jsonl').read_bytes().splitlines()) if r.get('sha256') and r.get('relative_path')}
refs={}
def read(p,h=None,local=False):
    p=Path(p);p=p if p.is_absolute() else root/p
    rel=p.relative_to(root).as_posix();b=p.read_bytes()
    digest=hashlib.sha256(b).hexdigest().upper()
    h=h or index.get(rel)
    assert (local and h is None) or h==digest,rel
    refs[rel]=dict(path=rel,sha256=digest,bytes=len(b),check='hash' if h else 'local_only')
    return b
def js(*args):return json.loads(read(*args))
def write(n,r):
    with (out/(n+'.csv')).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
s=js('F0F1_J_01/scope.json')['files']
g=js('F0F1_G2_01/result/cover.json')['leaves']
c=js('F0F1_J_01/result/certificate.json')
for name in ['F0F1_S_01/REPORT.md','F0F1_G2_01/REPORT.md','M3_M4_Engineering_20261214/review_v1/data/M3_cases.csv','M3_M4_Engineering_20261214/review_v1/data/M4_J_loads.csv']:read(name)
for name in ['F0F1_J_01/wrench.py','F0F1_G2_01/drive.py']:read(name,s[name])
read('F0F1_resume05/legacy_terms.py',local=True)
seed=js('F0F1_resume04/run/G0/context.json',s['F0F1_resume04/run/G0/context.json'])['seeds']
L=seed['L']['L'][0]*1000
assert len(g)==len(c['moving'])==17 and abs(L-315.706430880232)<1e-10
card=js('M0_M2_Engineering_20261214/M2_recovery/cards.json')['cards']
al,st=[card[k]['density']*1e-6 for k in ('164','89')]
q=next(root.glob('first_stage*/足轮双构型联合优化/方案B/*N16专用双驱动执行器设计需求反求'))
b='B_460行双通道需求.csv'
B=list(csv.DictReader(read(q/b,json.loads(read(q/'专项交付_SHA256.json',local=True))[b]['sha256']).decode('utf-8-sig').splitlines()))
assert len(B)==460
hist=defaultdict(list)
for r in B:
 for i in '12':
    hist[r['load_class']].append((float(r['tilt_max_channel'+i+'_deg']),r['post_id'],i))
# Midpoints plus direction perturbation. All bounds reported as engineering screens.
mid=lambda x:sum(x)/2
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
unit=lambda v:[a/m.hypot(*v) for a in v]
def perp(a,n):return unit([v-dot(a,n)*u for v,u in zip(a,n)])
def uv(p):return [mid(v) for v in p]
def rad(p):return m.hypot(*[(v[1]-v[0])/2 for v in p])
def angle(x):return m.degrees(m.asin(min(1,abs(x))))
def mis(a,b):return m.degrees(m.acos(min(1,abs(dot(a,b)))))
result=[]
for (lo,hi,n,h),(a0,b0,f,t) in zip(g,c['moving']):
    assert (lo,hi,n)==(a0,b0,f)
    geo=js('F0F1_G2_01/result/'+n,h)
    leg=js('F0F1_J_01/result/'+f,t)['legs']
    for i,side in enumerate('LR'):
        r,p=geo['drive'][i]['roll_pitch_deg']
        R,P=[m.radians(mid(v)) for v in (r,p)]
        a=[0,1,0];b=[m.sin(R)*m.sin(P),m.cos(R),-m.sin(R)*m.cos(P)]
        db=(r[1]-r[0]+p[1]-p[0])/2
        for j,point in enumerate(leg[i]['support']['outputs']):
            V,U=point['V_m'],point['U_m']
            diff=[v-u for v,u in zip(uv(V),uv(U))]
            dr=rad(V)+rad(U)
            assert abs(m.hypot(*diff)-L/1000)<=dr+1e-11
            dn=angle(dr/m.hypot(*diff))
            v=unit(diff);pa=perp(a,v);pb=perp(b,v)
            # Rod ends parallel in rod frame. V aligned by rotation around rod,
            # hence common bore normal follows projection of b onto v-perpendicular.
            assert dot(pa,pb)>0
            common=unit([x+y for x,y in zip(pa,pb)])
            # Rigorous geometric construction for screening: rotate midpoint bore
            # by the minimal rotation taking midpoint v to actual v (unknown roll free).
            assert abs(dot(common,v))<1e-10
            result.append(dict(leaf=n,side=side,channel=j+1,roll_pitch_half_deg=db,direction_half_deg=dn,
              U_min_mid_deg=angle(dot(a,v)),V_min_mid_deg=angle(dot(b,v)),projected_twist_mid_deg=mis(pa,pb),
              U_bisector_screen_deg=mis(a,common)+dn,V_bisector_screen_deg=mis(b,common)+dn+db,
              U_if_fixed_to_U_deg=mis(a,pa)+dn,V_if_fixed_to_U_deg=mis(b,pa)+dn+db,
              U_pin_force_N= m.hypot(*[max(map(abs,v)) for v in point['rod_force_on_rod_U_N']]),
              V_pin_force_N= m.hypot(*[max(map(abs,v)) for v in point['rod_force_on_rod_V_N']])))
assert len(result)==68
# Count once per complete geometry. All lengths mm, mass g, pressure MPa.
pi=m.pi;A=lambda d,i=0:pi*(d*d-i*i)/4
P=765.80
Ereq=P*L**2/pi**2 # N mm², equivalent pinned-pinned EI at unity
odds=[(10,9,24.7,.2),(12,11,30.3,.15)]
budget=[];rigid=[]
eye=al*A(18,12)*4
neck=al*4*10*4
pin=st*A(4)*18
collars=st*2*A(5.5,4)*2.5
cut=L-2*13
for od,id_,mu,dt in odds:
    sp=id_-.3
    cap=al*A(od)*2
    plug=al*A(sp,sp-2)*18
    joint=eye+neck+cap+plug
    # 1.8 g total design allocation (adhesive, retainers, finish, transitions).
    total=mu*cut/1000+2*(joint+pin+collars+3)+1.8
    budget.append(dict(od=od,id=id_,line_g_m=mu,cut_mm=cut,tube_g=mu*cut/1000,eye_g_each=eye,neck_g_each=neck,cap_g_each=cap,spigot_g_each=plug,
         joint_g_pair=2*joint,bearings_g_pair=6,pins_g_pair=2*pin,spacers_g_four=2*collars,allowance_g=1.8,total_g=total,residual_g=30-total,
         max_g_m=mu+(30-total)*1000/cut,spigot_od_mm=sp,spigot_id_mm=sp-2,adhesive_mean_MPa=P/(pi*sp*18),
         adhesive_vol_mm3_pair=2*A(id_,sp)*18,adhesive_vol_hi_mm3_pair=2*A(id_+.2,sp)*18))
    for key,d,i in [('nominal',od,id_),('thin_corner',od-dt,id_+.2)]:
        I=pi*(d**4-i**4)/64
        rigid.append(dict(od=od,case=key,D_mm=d,d_mm=i,I_mm4=I,A_mm2=A(d,i),uniaxial_MPa=P/A(d,i),required_GPa=Ereq/I/1000,
                   target1p5_GPa=1.5*Ereq/I/1000,P40_N=40000*I*pi**2/L**2,P64_N=64000*I*pi**2/L**2,
                   ratio40=40000*I/Ereq,ratio64=64000*I/Ereq))
# 770 is rounded up for nominal statics, not a dynamic factor.
F=770
assert max(max(z['U_pin_force_N'],z['V_pin_force_N']) for z in result)<=F
t=2.5; gap=10;B=5;d=4
arms={'uniform':.5*(t/2+B/4+(gap-B)/2),'point':(gap+t)/4,'cantilever':gap/2+t/2}
pins=[dict(model=k,lever_mm=v,M_Nmm=F*v,bend_MPa=32*F*v/(pi*d**3),avg_shear_MPa=F/A(d)/(1 if k=='cantilever' else 2)) for k,v in arms.items()]
out.mkdir()
for k,r in [('sources',list(refs.values())),('budget',budget),('buckling',rigid),('pin',pins),('tilt',result)]:write(k,r)
print('files',len(refs),len(result), 'P*L²/pi²',Ereq)
print({k:max(v) for k,v in hist.items()})
for key in list(result[0])[3:]:
    x=max(result,key=lambda r:r[key]);print(key,x[key],x['side'],x['channel'],x['leaf'])
print(budget[1],pins)
