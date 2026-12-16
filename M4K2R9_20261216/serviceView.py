from merge10 import *
u=get('serviceB.step');assert len(u)==22 and all(valid(v)[:2]==(1,True)for v in u)
a=local6()
q={'body':u[0],'shell':u[1],'plate':u[14],'nuts':g.compound(u[2:14:2]),'screw':g.compound(u[3:14:2]),'old':a['F1_0'],'new':u[15],'head':g.compound(u[16:]),'gauge':g.compound([bolt(1.6,[53*np.cos(j*math.pi/3),0,53*np.sin(j*math.pi/3)],-64,-39.5)for j in range(6)])}
m={k:g.mesh(v) for k,v in q.items()}
s=Path('detail.html').read_text(encoding='utf8')
a=s.split('const mesh=')[0]
tail=s.split('],hide=new Set()')[-1]
poses={}
for pose in ('blocked','clear','split'):
 poses[pose]=[[k,[1,0,0,0,1,0,0,0,1,0,(20+([44,12,-8,71,-35,0,-65,-65,-65][i]if pose=='split' else 0))/1000,0],i]for i,k in enumerate(m)if k!=('new' if pose=='blocked' else 'old')]
a=a.replace('六管局部让刀与后唇退让','后侧复紧工具通道').replace('id=compact>合装','id=blocked>原搭片').replace('id=open class=on>透视金属路径','id=clear class=on>开孔对照').replace('id=explode>分解','id=split>拆分')
a=a[:a.index('<p>六个')]+'<p>红色为 Ø3.2 工具包络。切换原搭片与开孔件，查看六处工具通道。选用加长套与带六角孔后头。</p><p>本页为独立维修性对照，未更改 K10A。开孔后的搭片强度待核。</p>'+a[a.index('</aside>'):]
tail=tail.replace("pose='open'","pose='clear'").replace('pose=="explode"','pose=="split"').replace('yaw=2.29;pitch=.39','yaw=pose=="split"?1.04:-.40;pitch=.35').replace('PCD 64 → 106','PCD 106 · 6 × Ø3.6').replace('九孔前接面 · 六管后接面','单边名义余量 0.20 mm').replace('?.74:1','?.66:1')
labels=['一体六管','打印余壳','后固定板','加长套','后螺钉','原搭片','开孔搭片','搭片紧固件','检具包络']
colors=['2c9292','94a7b5','415673','e79c32','e79c32','c0ad8b','c0ad8b','536575','df3445']
Path('service.html').write_text(a+'const mesh='+json.dumps(m,separators=(',',':'))+',poses='+json.dumps(poses)+',cent={},labels='+json.dumps(labels,ensure_ascii=False)+',colors='+json.dumps(colors)+',hide=new Set()'+tail,encoding='utf8')
Path('service.js').write_text(Path('detail.js').read_text().replace('detail.html','service.html').replace("'compact','open','explode'","'blocked','clear','split'"),encoding='utf8')
