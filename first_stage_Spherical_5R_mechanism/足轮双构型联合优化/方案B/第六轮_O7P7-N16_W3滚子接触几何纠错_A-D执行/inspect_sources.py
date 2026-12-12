from meter import *
r=read(O/'A_授权及冻结源原件.json')['index']
d=read(O/'A_同帧源数据.json')
with op('read','同帧行字段及两套独立数学行复核'):
    def get(k):
        p=Path(r[k]['path']);assert digest(p)==r[k]['sha256'];return p
    for k in ('B_W0_物理矩阵.json','D_W0_独立任务与速度核验.json','D_尺度阈值与W0共同域有据对照.json'):
        j=read(get(k));print(k,j.keys())
        for s,v in j.items():
            print(' ',s,type(v).__name__, list(v)[:28] if isinstance(v,dict) else len(v) if isinstance(v,list) else v)
            if k.startswith('D_尺度'): print(str(v)[:2000])
    print('archive',d['archive'].keys(),'E',d['archive']['E_seed'].keys(),d['archive']['E_seed']['g'],d['archive']['E_seed']['h'])
    print('right feature',d['archive']['E_seed']['rows'][0]['features'])
    for k,v in d['archive']['checks'].items():
        print('check',k,v.keys())
        if k.startswith('Q1'): print(str({a:b for a,b in v.items() if a not in ('x','A_eq','A_ub')})[:3300])
    print('bounds',str(d['mechanics']['root_bounds'])[:2400])
    print('B11',json.dumps(d['B11'],ensure_ascii=False)[:6500])
    print('base head',get('base.py').read_text('utf8').splitlines()[:18])
    print('model keys',d['mechanics']['model_points'].keys())
    print('archive 450',[(k,str(v)[:200]) for k,v in d['archive'].items() if k!='checks'])
    print('physical',[(i,l) for i,l in enumerate(get('physical.py').read_text('utf8').splitlines(),1) if l.startswith('def ')])