"""Offline archive projection only. python -B derive.py E:/Paraxis <new-output-directory>"""
from pathlib import Path
import sys, csv, hashlib, json, re, math
from decimal import Decimal as D
from collections import Counter
root=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
assert __debug__ and not out.exists()
m=root/'M0_M2_Engineering_20261214/M2_recovery'
s=root/'F0F1_S_01'
j=root/'F0F1_J_01'
h=lambda f:hashlib.sha256(f.read_bytes()).hexdigest().upper()
js=lambda f:json.loads(f.read_bytes())
refs={}
def read(f,expected=None):
    key=f.relative_to(root).as_posix()
    v=h(f)
    if expected:assert v==expected.upper(),key
    refs[key]=dict(path=key,bytes=f.stat().st_size,sha256=v,matched='yes' if expected else 'local_only')
    return f
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as t:return list(csv.DictReader(t))
def write(n,r):
    with (out/(n+'.csv')).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
def indexed(f):
    return read(f,index[f.relative_to(root).as_posix()])
index={r['relative_path']:r['sha256'] for r in map(json.loads,(root/'Paraxis_KB/index/evidence.jsonl').read_bytes().splitlines()) if r.get('sha256') and r.get('relative_path')}
fs=js(indexed(s/'scope.json'))['files']
f1=next(k for k in fs if k.endswith('/F1同姿质量与支承接口原量.json'))
mass=js(read(root/f1,fs[f1]))['mass']['parts']
for k in ('F0F1_S_01/mass.py','F0F1_resume04/run/G0/context.json'):read(root/k,fs[k])
seed=js(root/'F0F1_resume04/run/G0/context.json')['seeds']
q=(root/f1).parents[2]/'第六轮_N16专用双驱动执行器设计需求反求'
qa=js(read(q/'专项交付_SHA256.json'))
def old(n):return read(q/n,qa[n]['sha256'])
for n in ['D_每轴每足双足质量分配.csv','D_质量分配与输入卡.md','A_双侧接口与装拆条件.md','B_行程与同帧速度口径.md','C_六维扳手与支承换算.md','A_双通道共用分区包络控制行.csv']:old(n)
for f in [s/'REPORT.md',s/'rod.md',j/'REPORT.md',j/'wrench.md',root/'M3_M4_Engineering_20261214/JP.md',m/'JP.md',m/'REPORT.md']:read(f,index.get(f.relative_to(root).as_posix()))
cert=js(indexed(j/'result/certificate.json'))
fj=js(read(j/'scope.json',cert['scope']))['files']
read(j/'wrench.py',fj.get('F0F1_J_01/wrench.py'))
bom=rows(indexed(m/'material_BOM.csv'))
# Math points, CAD leaves and real lines live in separate columns.
groups={
'leg_drive':('腿电机','八台称量边界及线缆，排除另计法兰'),
'links':('平面杆系','杆、分叉、C/P 铰接组件分开称量'),
'main':('主轮总成','胎、毂、驱动和轴承明确整套包含关系'),
'aux':('辅助轮总成','轮体及轴，按 W0 左右各一'),
'retained':('足踝保留件','座、载架、轴、抗转、足部编码器及线束紧固件'),
'plate':('足板','实板开槽、覆盖层及固定边界'),
'drive':('N16 驱动','按交付边界含减速器，输出轴与支承归属逐件裁定'),
'crank':('曲柄','含法兰时排除驱动侧重计'),
'rod':('长杆组件','管、Joint、销、轴承及锁止件逐项拆分，主机侧销按实际宿主转列'),
'bridge':('桥及支承','共壳仅一次，扣除已在驱动内的支承'),
'clamp':('夹具','两脚为一足一组，紧固件按归属计一次'),
'battery':('电池','电芯、保护板、封装、接头边界'),
'body':('机身及未单列件','上部球面连杆及法兰、骨架、电控、非足部线束与紧固件逐项拆分，余额不可充作实测')}
def mathkey(name):
    if '.' in name:return 'leg_drive'
    if name in ('battery','remaining_chassis'):return 'battery' if name=='battery' else 'body'
    x=name[2:]
    if x in ['OC','OD','CPE','DP']:return 'links'
    return {'WM':'main','WA':'aux','add A sole':'plate','驱动':'drive','曲柄':'crank','长杆':'rod','支承桥':'bridge','夹具':'clamp'}.get(x.rstrip('12'),'retained')
def cadkey(role):
    x=role.split('.')[1]
    if x.startswith('N'):
        return {'case':'drive','shaft':'drive','near':'bridge','far':'bridge','crank':'crank','rod':'rod','Ueye':'rod','Veye':'rod','Upin':'rod','Vpin':'rod'}[x[3:]]
    for key,l in [('leg_drive','M1 M2 M3 M4'),('main','wheel hub'),('aux','aux_wheel aux_axle'),('plate','footplate'),('links','OC OD CPE DP CPE_other C P'),('bridge','bridge bridge_cross'),('clamp','clamp1 clamp2'),('body','hip_reference L1 L2 L3 L4 G2_L1 G2_L2 G2_L3 G2_L4'),('retained','CPE_seat Pitch_axis Roll_axis Pitch_bearing_positive Roll_bearing_positive sole_pedestal carrier yaw_key')]:
        if x in l.split():return key
    raise ValueError(x)
assert len(mass)==len({x['name'] for x in mass})==50
assert len(bom)==len({x['file'] for x in bom})==78
roles=[z for x in bom for z in x['roles'].split('|')]
assert len(roles)==len(set(roles))==113
for x in bom:assert len(x['roles'].split('|'))==int(x['qty']) and len({cadkey(r) for r in x['roles'].split('|')})==1
budget=[]
for key,(title,need) in groups.items():
    a=[r for r in mass if mathkey(r['name'])==key]
    b=[r for r in bom if cadkey(r['roles'].split('|')[0])==key]
    budget.append(dict(group=key,title=title,math_g=sum(D(str(r['m']))*1000 for r in a),math_points='|'.join(r['name'] for r in a),CAD_leaves=sum(int(r['qty']) for r in b),CAD_roles='|'.join(r['roles'] for r in b),CAD_default_g=sum((D(r['source_kg'])*1000 for r in b),D(0)) if b else '',physical_g='',source='',boundary=need))
tot={b['group']:b['math_g'] for b in budget}
assert abs(sum(tot.values())-15000)<D('1e-8') and sum(b['CAD_leaves'] for b in budget)==113
assert sum(tot[k] for k in ('drive','rod','crank','bridge','clamp'))==1300 and tot['leg_drive']==6240
assert abs(sum(tot[k] for k in ('main','aux'))-2460)<D('1e-9')
cases=[]
for target in (210,220,235,250):
    delta=4*(target-210)
    cases.append(dict(unit_g=target,status={210:'数学对照',235:'A1 中点试算'}.get(target,'目标端点'),both_drives_per_foot_g=2*target,peripheral_cap_per_foot_g=650-2*target,needed_saving_per_foot_g=delta//2,other_than_drives_after_bridge_clamp_cranks_per_foot_g=650-2*target-80-30-40,all_other_system_cap_g=15000-6240-4*target,unchanged_others_total_g=15000+delta))
geometry=rows(old('A_接口点与两外向轴.csv'))
interfaces=[]
for side in 'LR':
    g=seed[side]
    assert g['width_mm']==120 and g['rho_m']==.024
    def at(ref):return next(a for a in geometry if a['side']==side and a['ref']==ref)
    for i in [1,2]:
        o=at('O'+str(i));u=at('U'+str(i)+' E0')
        assert math.dist(json.loads(o['comp_xyz_m']),g['o'][i-1])<1e-12
        assert abs(math.dist(json.loads(o['native_xyz_mm']),json.loads(u['native_xyz_mm']))-24)<1e-10
        assert abs(g['L'][i-1]*1000-315.706430880232)<1e-10
        interfaces.append(dict(side=side,channel=i,F_native_mm=at('F')['native_xyz_mm'],O_native_mm=o['native_xyz_mm'],U_E0_native_mm=u['native_xyz_mm'],axis_native=o['phys_outward_native'],axis_E_comp=g['physical_outward'][i-1],sign=g['axis_sign'][i-1],eye_m=g['L'][i-1],flange_d_mm='',bearing_span_mm='',tube_cut_mm='',joint_U_offset_mm='',joint_V_offset_mm=''))
B=rows(old('B_460行双通道需求.csv'));C=rows(old('C_O1_O2_F六维扳手.csv'))
loaded={r['post_id']:r for r in B if r['load_available']=='True'}
assert len({r['post_id'] for r in B})==len(B)==460 and len(loaded)==264
assert Counter((r['post_id'],r['reference']) for r in C)==Counter((k,v) for k in loaded for v in ['O1','O2','F'])
for r in C:
    b=loaded[r['post_id']]
    assert all(b[k]==r[k] for k in ('side','call','frame','force_key','version'))
    if r['reference']!='F':assert abs(float(r['actuator_hold_on_crank_Nm'])-float(b['tau'+r['channel']+'_Nm']))<1e-9
I=rows(indexed(s/'intervals.csv'))
assert len(cert['moving'])==len(I)==17 and set(cert['same_pose'])=={'F0','S0','S1','C-Z','C-P','D-Z','D-P'}
files=[(k+'.json',v,'','') for k,v in cert['same_pose'].items()]
for z,(a,b,n,v) in zip(I,cert['moving']):
    assert [float(z['s0']),float(z['s1'])]==[a,b]
    files.append((n,v,a,b))
loads=[]
for n,v,a,b in files:
    doc=js(read(j/'result'/n,v))
    for side,leg in zip('LR',doc['legs']):
        assert leg['support']['frame']=='E computational'
        for i,o in enumerate(leg['support']['outputs']):
            r=dict(file=n,s0=a,s1=b,side=side,channel=i+1,work_margin_Nm=leg['work_Nm'][4+i])
            for name,pair in [('hold_Nm',leg['tau_Nm'][4+i]),('compression_N',leg['rod_load_N'][i]),('axial_N',o['axial_N'])]:
                assert pair[0]<=pair[1]
                r[name+'_lo'],r[name+'_hi']=pair
            for name in ['near_N','far_N','O_on_support','rod_force_on_rod_U_N','rod_force_on_rod_V_N']:r[name]=json.dumps(o[name])
            loads.append(r)
assert len(loads)==96
envelope=[]
for side in 'LR':
 for i in [1,2]:
    items=[r for r in loads if r['side']==side and r['channel']==i]
    for k in ('hold_Nm','compression_N','axial_N'):
        l=min(items,key=lambda x:x[k+'_lo']);u=max(items,key=lambda x:x[k+'_hi'])
        envelope.append(dict(side=side,channel=i,quantity=k,lo=l[k+'_lo'],lo_source=l['file'],hi=u[k+'_hi'],hi_source=u['file']))
out.mkdir()
for n,r in [('M3_groups',budget),('M3_cases',cases),('M4_interfaces',interfaces),('M4_J_loads',loads),('M4_J_ranges',envelope),('sources',list(refs.values()))]:write(n,r)
print('sources',len(refs),'matched',sum(x['matched']=='yes' for x in refs.values()))
for r in envelope: print(*r.values())
print([(b['group'],round(b['math_g'],3),b['CAD_leaves']) for b in budget])
