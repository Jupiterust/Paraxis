from meter import *
from io import StringIO
from csv import DictReader
from fractions import Fraction
import re
BASE=O.parent
P=BASE/'第六轮_任务书待联合审核'
STEM='Paraxis_O7P7-N16_W3辅助轮滚子接触几何纠错与Q1受限同点比较'
DOC=P/(STEM+'_A-D正式执行任务书_v1.0_待三方签批.md')
SIGNED=P/(STEM+'_A-D正式执行任务书_v1.0_分析Agent1签批与三方登记.md')
JP=P/(STEM+'_A-D正式执行任务书_v1.0_两方签批登记.md')

def freeze():
    assert read(O/'A_启动验收.json')['passed']
    registry={}
    def source(p,use,wanted=None):
        p=p.resolve()
        h=digest(p);n=p.stat().st_size
        if wanted:assert (n,h)==wanted,p
        registry[p.name]=dict(path=str(p),sha256=h,size=n,expected=wanted[1] if wanted else None,uses=use)
        emit0('source_read',path=str(p),digest=h,bytes=n,source=use)
        return p.read_text(encoding='utf-8-sig')
    with op('read','三方原件、JP原始授权及18项固定指纹'):
        src=source(DOC,'签批原稿',(18893,SHA))
        ss=source(SIGNED,'分析Agent1与三方签批')
        jj=source(JP,'JP原始授权及原项目分析Agent2')
        assert SHA in ss and SHA in jj and '我也同意' in jj
        link=re.findall(r'\]\(<([^>]+)>\)\s*\|[^|]+\|\s*(\d+)\s*\|\s*\x60([A-F0-9]{64})\x60',src)
        assert len(link)==18
        a={}
        for path,n,h in link:
            p=(P/path).resolve()
            a[p.name]=source(p,'附录直接冻结文件',(int(n),h))
        fronts=dict(tasks=str(DOC),team=str(SIGNED),jp=str(JP),sha256=SHA,
           original_confirmation='JP 在 W3 A～D 签批消息末尾回复“我也同意”，下一条给出完整指纹。',
           index=registry,count_direct=len(link),baseline=12521,previous_12='已封存',prior_18='待原三方裁定')
        write('A_授权及冻结源原件.json',fronts)
        q=json.loads(a['B_唯一端点四项改善与滚动.json'])
        raw=json.loads(a['G_endpoint.json'])['W3']
        anchors=json.loads(a['C_上部与姿态锚点.json'])['configs']
        cards=list(DictReader(StringIO(a['D_W0双侧22张定姿接口记录.csv'])))
        require=[next(row for row in cards if row['配置']==conf and row['侧']==side)
           for conf in ('Q1_K012','Wheel_450') for side in ('R','L')]
        assert raw['E_seed']['id']==0 and raw['E_seed']['config']=='Q1_K012'
        water=dict(archive=raw,anchors={name:anchors[name] for name in ('Q1_K012','Wheel_450')},interface=require,
            mechanics={k:q[k] for k in ('key','s','body','model_points','root_bounds','nominal_phases','end_wheels','window','proof','material')},
            B11=json.loads(a['D_零偏航与收差排除证书.json']),
            original_W3_source_sha=registry['G_endpoint.json']['sha256'])
        write('A_同帧源数据.json',water)
        for name in ('base.py','engine.py'):
            print(name)
            for i,line in enumerate(a[name].splitlines(),1):
                if (name=='base.py' and (33<=i<=36 or 52<=i<=72)) or (name=='engine.py' and i<=33):
                    print(i,line)
        print('cards',[(r['配置'],r['侧'],r['轮心世界mm']) for r in require])
        print('right axes and tolerance',anchors['Q1_K012']['sides']['R'].keys())
        print('tag',q['key'],q['s'])
if __name__=='__main__':freeze()
