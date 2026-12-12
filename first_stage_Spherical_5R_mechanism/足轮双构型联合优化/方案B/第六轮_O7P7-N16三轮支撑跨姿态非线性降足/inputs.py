"""Signed direct files and frozen dependencies, one metered read per input."""
from control import *
from io import StringIO
from csv import DictReader
import re

P=BASE/'第六轮_O7P7-N16三轮支撑完整有界空间切向'
F=BASE/'第六轮_O7P7-N16三轮支撑X终点首个空间有限步'
Q=BASE/'第六轮_O7P7-N16三轮支撑空间协调降足与偏航窗口效率'
M=BASE/'第六轮_O7P7-N16三轮支撑局部延拓与方向效率'
Z=BASE/'第六轮_O7P7-N16三轮支撑分阶段净收益'
CAP=[2,2,.010,.002,.002,.050]
KEY='X_End_等收差净恢复_K012_lambda0.1'
TASK=TASKS/(TITLE+'_正式执行任务书_v1.0_待三方签批.md')
SIGNED=TASKS/(TITLE+'_v1.0_三方签批与负责人执行授权关联.md')

class Input:
    def __init__(self,m):
        self.m=m;self.files={};self.pin={};self.raw={}
    def set(self,p,n,s,via):
        p=p.resolve()
        if p in self.pin:assert self.pin[p][:2]==(n,s),p
        else:self.pin[p]=(n,s,str(via))
    def txt(self,p,use):
        p=p.resolve()
        if p not in self.raw:
            b=p.read_bytes();self.raw[p]=b
            d=digest(b); n=len(b); rec=self.pin.get(p)
            if rec:assert rec[:2]==(n,d),p
            self.files[p]=dict(path=str(p),size=n,sha256=d,expected_sha256=rec[1] if rec else None,
                               validation=rec[2] if rec else '本次实测锁定',uses=[])
        else:
            self.m.cache(str(p),self.files[p]['sha256'])
        self.files[p]['uses'].append(use)
        return self.raw[p].decode('utf-8-sig')
    def j(self,p,use):return json.loads(self.txt(p,use))
    def csv(self,p,use):return list(DictReader(StringIO(self.txt(p,use))))
    def finish(self):
        for p,r in self.files.items():
            r['post_sha256']=digest(p.read_bytes())
            assert r['post_sha256']==r['sha256'],p
        return list(self.files.values())
    def sign(self):
        self.set(TASK,18898,SHA,'用户及三方签批')
        content=self.txt(TASK,'原稿回读，抽取附录直接输入')
        signed=self.txt(SIGNED,'签批关联与负责人授权')
        assert SHA in signed and '三方签批齐备' in signed
        entries=re.findall(r'\]\(<([^>]+)>\)\s*·\s*([\d,]+)\s*字节\s*·\s*\x60([A-F0-9]{64})\x60',content)
        assert len(entries)==10
        for name,n,h in entries:
            p=(TASK.parent/name).resolve()
            self.set(p,int(n.replace(',','')),h,TASK)
            self.txt(p,'签批附录')
        for folder in (P,F,Q,M,Z):
            idx=folder/'交付_SHA256.json'
            for name,r in self.j(idx,'已发布交付版本摘要').items():
                self.set(folder/name,r['bytes'],r['sha256'],idx)
        prior=P/'A_原件与八行勘误.json'
        for r in self.j(prior,'逐项追溯上轮已有SHA及实际派生输入')['items']:
            self.set(Path(r['path']),r['bytes'],r['sha256'],prior)
        return self

def collect(m):
    inp=Input(m).sign()
    q=inp.j(P/'A_Q1速度和三域.json','完整Q1切向和输入余量')
    allw=inp.j(P/'B_完整查询与十二轴证书.json','B02/D2同源见证')
    w=next(v for v in allw if v['case']['id']=='B02' and v['domain']=='D2')
    j=inp.j(F/'B_唯一端点四项改善与滚动.json','坐标误差、分支及参考')
    aa=inp.j(F/'A_唯一目标与接触键.json','原量纲、方向支与验收门限')
    ref=inp.j(M/'A_签批回归与路线冻结.json','C1参考绝对机身、足印及窗口')
    rec=inp.j(Q/'A_Q1同点核验.json','Q1物理签名、材料点、既有方向、实测角窗')
    geom=inp.j(BASE/'第六轮_O7P7-N16三轮支撑左足与足位联合改善方向'/'A_状态与指纹.json','CE、OC、OD、CP、DP与主轮分点的冻结值')['frozen_geometry']
    rows=inp.csv(P/'C_原表413物理行.csv','原窗及代理留边')
    b11=inp.j(P/'B_符号阈值下偏航零值与恢复证书.json','净正收差偏航符号对照')
    assert q['key']==j['key']==aa['key']==KEY and j['only_mode']=='K012'
    assert q['reference_progress']==j['s']==aa['s']==17/1024 and j['arc']['pass_']
    assert rec['phases']==q['phases']==j['nominal_phases'] and q['headings'][0]<0
    assert j['end_wheels'][1]['contact_gap_m']>0
    assert all(len(w['contact_xyz_m'])==n for w,n in zip(j['end_wheels'],(1,4,1,4)))
    assert len(rows)==413 and w['case']['roll']==.010 and w['case']['tL']==w['case']['tB']==.60
    return inp,q,w,j,aa,ref,rec,geom,rows,b11
