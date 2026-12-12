"""Signed multistage comparison. Entry points have independent clocks."""
from collections import Counter
from csv import DictReader, DictWriter
from io import StringIO
from pathlib import Path
import hashlib
import json
import math
import re
import sys
from limits import Books, SHA, OUT, write_json, read

BASE=OUT.parent
T=BASE/'第六轮_任务书待联合审核'
P=BASE/'第六轮_O7P7-N16三轮支撑完整有界空间切向'
S=BASE/'第六轮_O7P7-N16三轮支撑X终点空间切向能力'
F=BASE/'第六轮_O7P7-N16三轮支撑X终点首个空间有限步'
Q=BASE/'第六轮_O7P7-N16三轮支撑空间协调降足与偏航窗口效率'
M=BASE/'第六轮_O7P7-N16三轮支撑局部延拓与方向效率'
CASE='Paraxis_O7P7-N16三轮支撑分阶段降足与调姿的净收益及多窗口代价'
KEY='X_End_等收差净恢复_K012_lambda0.1'
NAMES=['p','z','gamma_prime','omega_X','omega_Y','omega_Z']
CAP=[2.,2.,.010,.002,.002,.050]

def h(data):
    return hashlib.sha256(data).hexdigest().upper()

def dump(n,v):
    write_json(OUT/n,v)

def jr(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def table(n,records):
    with (OUT/n).open('w',newline='',encoding='utf-8-sig') as fp:
        wr=DictWriter(fp,fieldnames=list(dict.fromkeys(k for x in records for k in x)))
        wr.writeheader()
        for x in records:
            wr.writerow({k:json.dumps(v,ensure_ascii=False,allow_nan=False) if isinstance(v,(list,dict,tuple)) else v for k,v in x.items()})

class Inputs:
    def __init__(self,book,freeze=None):
        self.bk=book
        self.data={}
        self.pins={}
        self.obj={}
        self.previous={} if freeze is None else {Path(x['path']):x for x in freeze}
    def pin(self,p,length,digest,where):
        p=Path(p).resolve()
        if p in self.pins:
            assert self.pins[p][:2]==(length,digest),p
        else:
            self.pins[p]=(length,digest,str(where))
    def raw(self,p,use):
        p=Path(p).resolve()
        if p in self.obj:
            r=self.data[p]
            r['uses'].append(use)
            self.bk.cache(str(p),r['sha256'])
            return self.obj[p]
        raw=p.read_bytes()
        sha=h(raw)
        exp=self.pins.get(p)
        if exp:
            assert (len(raw),sha)==exp[:2],p
        if p in self.previous:
            before=self.previous[p]
            assert before['bytes']==len(raw) and before['sha256']==sha,p
            where=before['expected_source']
            self.bk.cache(str(p),sha)
        else:
            where='本次首读登记' if exp is None else exp[2]
        self.data[p]=dict(path=str(p),bytes=len(raw),sha256=sha,expected_source=where,uses=[use])
        self.obj[p]=raw
        return raw
    def txt(self,p,use):
        return self.raw(p,use).decode('utf-8-sig')
    def j(self,p,use):
        return json.loads(self.txt(p,use))
    def csv(self,p,use):
        return list(DictReader(StringIO(self.txt(p,use))))
    def finish(self):
        for p,r in self.data.items():
            r['after_sha256']=h(p.read_bytes())
            assert r['sha256']==r['after_sha256']
        return list(self.data.values())

def input_index(io):
    t=T/(CASE+'_正式执行任务书_v1.0_待三方签批.md')
    s=T/(CASE+'_正式执行任务书_v1.0_三方签批与负责人执行授权关联.md')
    io.pin(t,14484,SHA,s)
    io.pin(s,1979,'0D43F065A2EEF999A8304F3ED9ACA2C91C74C0191C551AB89945D96A6B20DC8A','本次授权原件指纹')
    signed=io.txt(s,'三方签批与负责人授权')
    content=io.txt(t,'正文、约束和签批附表')
    assert SHA in signed
    direct=re.findall(r'\]\(<([^>]+)>\)\s*\|\s*([\d,]+)\s*\|\s*\x60([A-F0-9]{64})\x60',content)
    assert len(direct)==10
    for path,n,pin in direct:
        p=(t.parent/path).resolve()
        io.pin(p,int(n.replace(',','')),pin,t)
        io.raw(p,'签批附表10项原件')
    for directory in (P,S,F,Q,M):
        mf=directory/'交付_SHA256.json'
        for key,raw in io.j(mf,'实际派生证据的版本索引').items():
            io.pin(directory/key,raw['bytes'],raw['sha256'],mf)
    a=io.j(P/'A_原件与八行勘误.json','从上一轮实际依赖签收到本次有限段输入')
    for rec in a['items']:
        p=Path(rec['path'])
        io.pin(p,rec['bytes'],rec['sha256'],P/'A_原件与八行勘误.json')
    for p,label in [
        (P/'执行与输入终检.json','上轮冻结累计与归档'),
        (F/'A_唯一目标与接触键.json','原段固定七输入、输入作用端及接触键'),
        (F/'D_独立原长度与轮带回代.json','终端轮轴与刚体独立回读'),
        (M/'X_End_B几何.json','首端Q原机身参考、方位、轮轴和相位'),
        (M/'A_签批回归与路线冻结.json','固定C1参考足印与坐标'),
        (S/'B_逐窗有符号代价.csv','首端真实相对旋转对数窗口的导数行'),
        (S/'A_空间约束来源和轮带索引.csv','两端共同K012的首端定义')]:
        io.raw(p,label)

def maxabs(a):
    return float(abs(a).max(initial=0.))

def pack_a(book):
    import numpy as np
    with book.pack('A','实际依赖、物理行及同点回归'):
        assert jr(OUT/'A_启动计量验收.json')['passed']
        io=Inputs(book)
        with book.operation('readonly','签批输入及实际传递依赖'):
            input_index(io)
            k=io.j(P/'A_Q1速度和三域.json','原同点完整速度与误差')
            c=io.j(F/'B_唯一端点四项改善与滚动.json','唯一完整存在的历史有限段')
            g=io.j(Q/'A_Q1同点核验.json','Q1轮轴非零航向及12轴原回归')
            b=io.j(P/'B_符号阈值下偏航零值与恢复证书.json','上轮B11资格')
            O=io.j(P/'B_完整查询与十二轴证书.json','上轮B02/D2完整证书')
            rows=io.csv(P/'C_原表413物理行.csv','413原行定义及误差')
        with book.operation('matrix','A01归档齐次行回代'):
            assert k['key']==c['key']==g['root_key']==KEY and k['reference_progress']==c['s']==17/1024
            assert c['only_mode']=='K012' and c['arc']['pass_']
            D=np.array(k['closed_basis'])
            D7=np.array(k['forward_basis_with_air_free_rotor'])
            G=np.array(k['rank']['physical_constraint'])
            V=np.array(k['inverse_map'])
            assert len(rows)==len(set(row['key'] for row in rows))==413
            assert D.shape==(24,6) and D7.shape==(24,7)
            eq_err=maxabs(G@D7)
            assert eq_err<1e-12
            active=[line for line in k['row_keys'] if line['kind']=='活动单边']
            assert len(active)==4
            rim_err=max(maxabs(np.array(line['row'])@D7) for line in active)
            assert rim_err<1e-12
        with book.operation('matrix','A02缩放等式秩独立回归'):
            row=np.array(k['rank']['row_scale'])
            col=np.array(k['rank']['column_scale'])
            with book.operation('matrix','A02.1显式奇异值分解'):
                sv=np.linalg.svd((G*col)/row[:,None],compute_uv=False)
            rank=int(sum(sv>1e-8))
            assert rank==17 and sv[16]>=k['rank']['scaled_sigma17_lower']
        with book.operation('matrix','A03独立输入往返及空轮核去除'):
            roundtrip=maxabs(V@D7-np.eye(7))
            assert roundtrip<1e-11 and maxabs(D7[:,:6]-D)<1e-11
            assert maxabs(D7[:,6]-np.eye(24)[21])<1e-12
            for index,axis in zip((0,2,3),('WM-L','WM-R','WA-R')):
                w=c['end_wheels'][index]
                assert w['wheel']==axis and abs(w['contact_gap_m'])<1e-7
            assert c['end_wheels'][1]['contact_gap_m']>0 and len(c['end_wheels'][3]['contact_xyz_m'])==4
            assert g['phases']==k['phases']==c['nominal_phases'] and abs(k['headings'][0])>1e-7
        with book.operation('matrix','A04材料点和输出系数的符号回读'):
            arow=np.array(k['metric_coeff']['a'])
            krow=np.array(k['metric_coeff']['k'])
            material=g['foot_material']
            assert krow[5]>0. and len(k['actuator_coeff_rad'])==12
            assert len(material)==6
            assert all(m['all_lower_upper_and_reference_same'] for m in material)
            assert maxabs(arow+1000*np.array(k['material'][0]['sole_world_linear_coeff'])[2])<1e-10
            assert all(m['min_max_reference_vertical_rate_same'] for m in k['material'])
            n16=np.array(k['actuator_coeff_rad'])[8:]
            assert n16.shape==(4,6) and maxabs(n16[2:])<1e-11
        with book.operation('readonly','上轮B11和B02/D2回归版本方向'):
            s=b['yaw_nonpositive_implies_collective_b_upper']
            proof=next(x for x in O if x['domain']=='D2' and x['case']['id']=='B02')
            cb=proof['case']
            assert s< -1.318725 and cb['fixed'] and cb['tB']==cb['tL']==.6 and cb['roll']==.010
            assert 1.4151277372<proof['range'][0]<1.4151277374 and 1.4151292285<proof['range'][1]<1.4151292287
            assert proof['metrics_enclosure']['b'][0]<=k['b_fixed'][0]
        categories=Counter(row['category'] for row in rows)
        sheets=[dict(key=a['key'],quantity=a['kind'],source='A_Q1速度和三域.json / row_keys',
               unit='m 或 rad，按行尺度',domain='Q1所有K012段，活动边逐段',
               coefficients=a['row'],error_type='归档同源恒等；数值只作回代',
               use='允许半空间的相加' if a['kind']=='活动单边' else '按原符号验收') for a in k['row_keys']]
        for name,r in k['metric_coeff'].items():
            sheets.append(dict(key=name,quantity='净任务线性行',source='A_Q1速度和三域.json / metric_coeff_enclosure',
                unit='deg' if name in ('k','roll') else 'mm',domain='固定Q1、相同物理坐标',
                coefficients=r,bounds=k['metric_coeff_enclosure'][name],error_type='原包络；净向量只传播一次',use='同源加性'))
        for i,a in enumerate(k['actuator_coeff_rad']):
            sheets.append(dict(key=axis_name(i),quantity='物理轴增量映射',source='A_Q1速度和三域.json / actuator_coeff_rad',
                unit='rad',domain='同一闭链分支、同一曲柄物理外向轴',
                coefficients=a,error_type='归档名义雅可比；解析不等式逐物理真系数成立，数值包络另证',use='带号加性；行程、热及持续容量独立'))
        for row in rows:
            sheets.append(dict(key=row['key'],quantity=row['category'],source='C_原表413物理行.csv',
                unit=row['unit'],domain='Q1冻结窗口版本',coefficients=row['coeff'] or None,
                error_type='继承；不线性化范数、切换特征或工程未知行',use=row['type'] or '保留物理类别'))
        table('A_物理行可加性.csv',sheets)
        dump('A_Q1回归.json',dict(passed=True,point=KEY,s=17/1024,basis_inputs=NAMES,cap=CAP,shape_rank=rank,
            null_dimension=7,removable_null='只有WA-L相位，已固定空转率为零',
            resolved='Gv=0的全核由六构型速度与一空中轮相位恢复；轮缘由同源相容行钉住',
            max_eq_residual=eq_err,max_rim_roundoff=rim_err,max_inverse_roundtrip=roundtrip,scaled_sv=sv.tolist(),
            single_side_rows=active,proof_row_count=dict(categories),b11_nonpositive_yaw_b_upper=s,
            previous_B02_D2_kappa_range=proof['range'],material='原8个顶点全部并列；足板世界Roll、Pitch速度为零，最低、E参考与最高材料点的垂直速度相同',
            parent_checks=['四个支持点共用WA-R轮轴与相位','两主轮活动侧边非穿透','两足和WA-L零载','原空间踝相对Yaw锁定']))
        dump('A_输入清单.json',io.finish())

def axis_name(i):
    if i<8:return f"{'LR'[i//4]}_M{i%4+1}"
    return f"{'LR'[(i-8)//2]}_N16_{(i-8)%2+1}"
