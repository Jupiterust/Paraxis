from prep11 import *
s=Path('detail.html').read_text(encoding='utf8')
a=s.split('const mesh=')[0]
a=a[:a.index('<header>')]+"""<header><div><b>PARAXIS　 /　 M4-K2　 /　 K11</b><h1>拉紧件与机械止转</h1></div><a href="K11H.html">返回四电机总成</a></header><main><section><nav><button id=compact>开孔维修 H</button><button id=open>锁芯合装 L</button><button id=explode class=on>锁芯拆分 L</button><button id=vent>余壳开窗</button><button id=reset>复位</button></nav><canvas id=cv></canvas></section><aside><small>单台对照　/　mm</small><br><strong id=num></strong><div id=cap></div><div id=list></div><p>金色为前套与增强后头，红色为六枚相位配制的锁芯。H 有工具孔，L 有六角盲窝。开窗壳体为独立对照。</p><p>锁芯装入前需确认螺钉相位，拆搭片后需托持。未计螺纹实形和相位公差。</p></aside></main><footer>拖动旋转，滚轮缩放。点击图例切换显示。分解仅示意相对位置。</footer><script>"""
tail=s.split('],hide=new Set()')[-1].replace("pose='open'","pose='explode'").replace("yaw=2.29;pitch=.39",'yaw=pose=="explode"?1.10:-.45;pitch=.34').replace('?.74:1','?.61:1').replace("'PCD 64 → 106'",'({compact:"Head11",open:"Lock11",explode:"Lock11",vent:"Shell11"})[pose]').replace("'九孔前接面 · 六管后接面'",'({compact:"Ø3.6 通道 · 无止转芯",open:"盲窝背厚 0.65",explode:"AF2.48 → AF4 · 单配",vent:"独立减料 · 未集成"})[pose]')
poses={};mesh={}
for tag in ['Head11','Lock11']:
 u=get('head/'+tag+'.step')
 parts=[u[0],u[1],u[14],g.compound(u[2:14:2]),g.compound(u[3:14:2]),u[15],g.compound(u[16:22])]
 if len(u)>22:parts.append(g.compound(u[22:]))
 for j,v in enumerate(parts):mesh[tag+str(j)]=g.mesh(v)
 for h in (['compact'] if len(u)==22 else ['open','explode']):
  poses[h]=[[tag+str(j),[1,0,0,0,1,0,0,0,1,0,(19+([49,12,-9,74,-40,-102,-120,-73][j] if h=='explode' else 0))/1000,0],j]for j in range(len(parts))]
mesh['vent']=g.mesh(get('Shell11.step')[0])
poses['vent']=[['vent',[1,0,0,0,1,0,0,0,1,0,.018,0],1]]
labels=['六管前件','余壳','后板','前套','后螺钉','搭接片','搭片紧固件','止转芯']
colors=['27877d','8ba2b4','334b72','dba23a','e89623','bca674','607385','eb364f']
Path('compare.html').write_text(a+'const mesh='+json.dumps(mesh,separators=(',',':'))+',poses='+json.dumps(poses)+',cent={},labels='+json.dumps(labels,ensure_ascii=False)+',colors='+json.dumps(colors)+',hide=new Set()'+tail,encoding='utf8')
Path('compare.js').write_text(Path('detail.js').read_text().replace('detail.html','compare.html').replace("'compact','open','explode'","'compact','open','explode','vent'").replace('../K11','../lock11'))

