from prep12 import *
s=(u11/'detail.html').read_text(encoding='utf8')
a=s[:s.index('<header>')].replace('K11H','K12')
a+="""<header><div><b>PARAXIS　 /　 M4-K2　 /　 K12</b><h1>搭接片、锁芯与拆装路径</h1></div><a href="K12R.html">查看 R 四电机</a></header><main><section><nav><button id=s class=on>完整片 S</button><button id=h>平孔 H</button><button id=r>加厚 R</button><button id=l>锁芯对照</button><button id=split>拆分</button><button id=hit>直接退片</button><button id=first>线束先退</button><button id=reset>复位</button></nav><canvas id=cv></canvas></section><aside><small>单台对照　/　点击图例切换显示</small><br><strong id=num></strong><div id=cap></div><div id=list></div><p>红色为假设线束。直接退片时隐藏其紧固件，搭片退 5 mm 与线束相交。线束先退仅示意轴向 25 mm。</p><p>紫色是双耳锁芯。该方案已判退。螺纹、实际插头和机身均未建模。</p></aside></main><footer>拖动旋转，滚轮缩放。拆分视图只供识别零件。</footer><script>"""
tail=s.split('],hide=new Set()')[-1].replace("pose='open'","pose='s'").replace("yaw=2.29;pitch=.39",'yaw=pose=="split"?1.10:-.62;pitch=.48').replace('pose=="explode"','pose=="split"').replace('?.74:1','?.6:1').replace("'PCD 64 → 106'",'({s:"K12S",h:"K11H",r:"K12R",l:"Lock12",split:"Lock12",hit:"−5 mm",first:"−25 mm"})[pose]').replace("'九孔前接面 · 六管后接面'",'({s:"完整搭片 · 无工具孔",h:"平孔 · Ø3.6",r:"六处凸台 · 增厚 1.9",l:"同坯胀形 · 判退",split:"同坯胀形 · 判退",hit:"S 搭片与线束交叠 48.01 mm³",first:"线束相对搭片与螺头余 3.50 mm"})[pose]')
poses={};mesh={}
for tag,u in [('s',get('K12S_local.step')),('r',get('K12R_local.step')),('h',read11('Head11')),('l',get('lock/Lock12.step'))]:
 parts=[u[0],u[1],u[14],g.compound(u[2:14:2]),g.compound(u[3:14:2]),u[15],g.compound(u[16:22]),get(k4/'fixed/WireEnvelope.step')[0]]
 if len(u)>22:parts.append(g.compound(u[22:]))
 def key(j):return (tag if j==5 or tag=='l' and j in (0,3,4,8)else 's')+str(j)
 for j,v in enumerate(parts):
  if key(j)not in mesh:mesh[key(j)]=g.mesh(v)
 for h in {'s':['s','hit','first'],'l':['l','split']}.get(tag,[tag]):
  ys=[49,12,-9,74,-40,-102,-120,0,-73] if h=='split'else [0]*9
  if h=='hit':ys[5]=-5
  if h=='first':ys[7]=-25
  poses[h]=[[key(j),[1,0,0,0,1,0,0,0,1,0,(19+ys[j])/1000,0],j]for j in range(len(parts))if (j!=6 or h!='hit') and (j!=7 or h!='split')]
labels=['六管前件','余壳','后板','前套','增强后头','搭接片','搭片紧固件','线束代理','胀形芯']
colors=['27877d','8ba2b4','334b72','dba23a','e89623','bca674','607385','eb364f','9948bb']
Path('compare.html').write_text(a+'const mesh='+json.dumps(mesh,separators=(',',':'))+',poses='+json.dumps(poses)+',cent={},labels='+json.dumps(labels,ensure_ascii=False)+',colors='+json.dumps(colors)+',hide=new Set()'+tail,encoding='utf8')
Path('compare.js').write_text((u11/'compare.js').read_text().replace("'compact','open','explode','vent'","'s','r','h','l','split','hit','first'").replace('../lock11','../plates12'))

