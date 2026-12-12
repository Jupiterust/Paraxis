"""Register original source identity; does no matrix or physics calculation."""
from ledger import *
from csv import DictReader
from io import StringIO
from zipfile import ZipFile
import re,sys
T=BASE/'第六轮_任务书待联合审核'
TITLE='Paraxis_O7P7-N16辅助轮更换后十二主动轴可用运动方向与零偏航降足验证'
F=BASE/'第六轮_O7P7-N16三轮支撑X终点首个空间有限步'
S=BASE/'第六轮_O7P7-N16三轮支撑完整有界空间切向'
G=BASE/'第六轮_O7P7-N16辅助轮参数化机构联合优化_A至G执行'
class Source:
    def __init__(self,m):self.m=m;self.reg={};self.data={};self.pins={}
    def get(self,p,use,verify=None):
        p=p.resolve()
        if p in self.reg:
            self.reg[p]['uses'].append(use)
            self.m.emit('cache',path=str(p),sha256=self.reg[p]['sha256'],purpose=use)
            return self.data[p]
        with self.m.op('read',None,str(p),verify[1] if verify else SHA):
            b=p.read_bytes(); h=sha(b)
            if verify:assert (len(b),h)==verify,p
            self.reg[p]=dict(path=str(p),bytes=len(b),sha256=h,expected=verify[1] if verify else None,uses=[use])
            self.data[p]=b
            return b
    def text(self,p,use,verify=None):return self.get(p,use,verify).decode('utf-8-sig')
    def json(self,p,use,verify=None):return json.loads(self.text(p,use,verify))
    def old_pin(self,p):
        mp={**self.pins}
        return mp.get(p.resolve())
    def known(self,p,use):
        return self.get(p,use,self.old_pin(p))
    def add_index(self,folder):
        s=self.json(folder/'交付_SHA256.json','交付索引')
        for k,v in s.items():
            self.pins[(folder/k).resolve()]=(v['bytes'],v['sha256'])

def main():
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter('A'); assert load(O/'A_计量空数据验收.json')['passed']
    with m.package('正式源回读、原安装身份与相位配准'):
        r=Source(m)
        path=T/(TITLE+'_A-D正式执行任务书_v1.0_待三方签批.md')
        raw=r.text(path,'签批边界',(21652,SHA))
        sig=T/(TITLE+'_A-D正式执行任务书_v1.0_签批登记.md')
        rec=r.text(sig,'三方签批及登记指纹')
        assert SHA in rec
        save('A_JP原始执行授权关联.json',dict(role='项目负责人 JP',message_position='本次用户首条明确执行指令',
           exact_excerpt='我以项目负责人 JP 身份正式授权你按该稿启动计量及 A 包，请将本消息关联为原始执行授权。',
           sha256=SHA,bytes=21652,signed_record=str(sig),baseline=12485,remaining=11515,prior_18='待原三方裁定；不转入'))
        zipn=T/(TITLE+'_A-D正式执行任务书_v1.0_三方送签包.zip')
        from io import BytesIO
        with ZipFile(BytesIO(r.get(zipn,'送签压缩包'))) as zz:
            zip_list=zz.namelist()
            match=[n for n in zip_list if n.endswith('.md') and sha(zz.read(n))==SHA]
            assert len(match)==1
        refs=re.findall(r'\]\(<([^>]+)>\)\s*[　 ]+([\d,]+)\s*字节，\x60([0-9A-F]{64})\x60',raw)
        assert len(refs)==19,len(refs)
        direct={}
        for name,n,h in refs:
            fx=(T/name).resolve()
            b=r.get(fx,'签批附录直接源',(int(n.replace(',','')),h))
            direct[fx.name]=str(fx)
        for d in (S,F):r.add_index(d)
        # Direct dependencies invoked by the physical reconstruction are
        # read as data, not imported as legacy execution.
        required=[
            (F/'A_唯一目标与接触键.json','Q1原接触键、依赖、误差、阈值'),
            (F/'C_轮带力变量索引.json','W0逐轮胎带力槽'),
            (F/'C_唯一端点主配载.json','W0原载荷及物理侧'),
            (F/'D_独立配载.json','W0独立原载荷复核'),
            (BASE/'第六轮_O7P7-N16三轮支撑左足与足位联合改善方向'/'A_状态与指纹.json','冻结O7P7杆长、轨距、轮组'),
            (S/'A_原件与八行勘误.json','传递依赖及原几何已核指纹'),
        ]
        for f,label in required:r.known(f,label)
        old_geo=r.json(S/'A_原件与八行勘误.json','复用已读来源定位')
        for rec in old_geo['items']:r.pins[Path(rec['path']).resolve()]=(rec['bytes'],rec['sha256'])
        modelr=BASE.parent.parent
        for file in ['paraxis_contact_model.py','screen_four_angles.py','paraxis_stage_b_ankle.py']:
            r.known(modelr/file,'原数学闭环解析来源')
        for file in ('n16_model.py','A0_签批附录34项指纹.json'):
            r.known(BASE/'第六轮_O7P7-N16十二轴整机与双侧卸载'/file,'N16原生图表、运输变换与角轴符号')
        a=r.json(BASE/'第六轮_O7P7-N16十二轴整机与双侧卸载'/'A0_签批附录34项指纹.json','足板材料来源定位')
        e=next(x for x in a['appendix'] if int(x['id'])==33)
        profile=r.json(Path(e['path']),'真实A板材料点',(e['nbytes'],e['expected']))
        save('A_输入与坐标注册.json',dict(direct=direct,task=dict(path=str(path),sha256=SHA),
            raw_geometry=['P0_02_关节轴线.csv','P0_02_关节安装面与质量.json','02_坐标与运动副表.json','B_冻结种子杆长与分支.csv'],
            previous_comparison=['A_Q1速度和三域.json','B_符号阈值下偏航零值与恢复证书.json','B_完整查询与十二轴证书.json'],
            candidate_and_force=['G_endpoint.json','C_轮带力变量索引.json','C_唯一端点主配载.json','D_独立配载.json'],
            anchor='Q1/X_End_等收差净恢复_K012_lambda0.1',s='17/1024',phase='左辅轮未定，保留零载正隙',
            units='原轴线及原生图表保留mm/deg，后续物理速度世界m/rad',send_fs=zip_list,
            material_feature_keys=[x['properties'] for x in profile['features'] if x['properties'].get('profile')=='HPT_slot32'],
            files=list(r.reg.values())))
        for p,d in r.reg.items():
            assert sha(p.read_bytes())==d['sha256'],p
        print('A inputs',len(r.reg))
if __name__=='__main__':main()
