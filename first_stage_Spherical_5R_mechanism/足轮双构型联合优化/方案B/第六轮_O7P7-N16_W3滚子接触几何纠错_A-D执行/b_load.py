from meter import *
from wrench import *
r=read(O/'A_授权及冻结源原件.json')['index']
g=read(O/'A_接触关口.json');d=read(O/'A_同帧源数据.json')
with op('read','B关口和同帧谱系'):
 b=read(O/'B2_独立速度与旧证书逐项.json')
 assert g['pass_A'] and b['strict_certificate']
for slot,n in [('B3','DS'),('B4','IPM')]:
 with op('explicit',slot,r['G_endpoint.json']['sha256']):
    data=transfer(g,d['archive']['checks']['Q1_K012_'+n])
    write(slot+'_原向量与纠正后端点力.json',data | {}) if False else write(slot+'_原向量与纠正后端点力.json',json.loads(json.dumps(data,default=lambda x:x.tolist())))
    print(slot,data['new_ground_on_roller_world_N'],data['move_delta_moment_Nm'])
write('B_放行及输入指纹.json',dict(pass_loads=True,scope='Q1名义双端固定活动支，三轮正载，同点静力复用',
       sources={k:digest(O/k) for k in ['A_接触关口.json','B1_纠正W3物理矩阵.json',
       'B2_独立速度与旧证书逐项.json','B3_原向量与纠正后端点力.json','B4_原向量与纠正后端点力.json']}))