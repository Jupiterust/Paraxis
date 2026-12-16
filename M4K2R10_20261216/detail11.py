from pathlib import Path
import json
s=Path('K11H.html').read_text()
a,tail=s.split('const mesh=')
mesh=json.loads(tail.split(',poses=')[0])
sub={k:mesh[k] for k in ['X1','Y1','motor2','motor1']}
pose={}
for name,sep,shell in [('compact',0,1),('open',0,0),('explode',1,1)]:
 pose[name]=[[k,[1,0,0,0,1,0,0,0,1,0,(18+dy*sep)/1000,0],i] for i,(k,dy) in enumerate(zip(sub,[50,0,-60,-100])) if i!=2 or shell]
a=a.split('<header>')[0]+"""<header><div><b>PARAXIS　 /　 M4-K2　 /　 K11H</b><h1>主装 H · 六管拉紧组件</h1></div><a href="K11H.html">返回总成</a></header><main><section><nav><button id=compact>合装</button><button id=open class=on>透视金属路径</button><button id=explode>分解</button><button id=reset>复位</button></nav><canvas id=cv></canvas></section><aside><small>单台局部试装 · mm</small><br><strong id=num></strong><div id=cap></div><div id=list></div><p>六个 Ø6.8 止口进入后板，三处凸键约束余壳。青色座环与管根为一体。Ø3 刀具让位，余壳后唇退 0.63。后头 Ø5.8，盲六角底厚 1.35。</p><p>分解仅供辨识。未显示针轮、内轴承、九孔螺钉及机身。</p></aside></main><footer>拖动旋转，滚轮缩放，点击图例切换可见性。分解方向不代表装配路径。</footer><script>"""
tail=tail.split('],hide=new Set()')[1]
tail=tail.replace("view='roots',pose='V0L'","view='roots',pose='open'").replace('yaw=-.52;pitch=.54','yaw=2.29;pitch=.39')
tail=tail[:tail.index("el('num').textContent")]+"""el('num').textContent='PCD 64 → 106';el('cap').textContent='九孔前接面 · 六管后接面';
"""+tail[tail.index('const a=[0,0,0]'):]
tail=tail.replace('roots:[25,20,0]','roots:[0,pose=="explode"?-25:0,0]').replace('Math.min(w/380,h/310)','Math.min(w/163,h/147)*(pose=="explode"?.74:1)')
tail=tail[:tail.index('for(const group of')] + """for(let k of Object.keys(poses))el(k).onclick=()=>{pose=k;for(let x of Object.keys(poses))el(x).classList.toggle('on',x==k);show()};el('reset').onclick=show;window.onresize=update;show()</script></html>"""
s=a+'const mesh='+json.dumps(sub,separators=(',',':'))+',poses='+json.dumps(pose)+',cent={},labels=["金属一体座环与管根","拉紧件","打印余壳","三凸键后板"],colors=["319d99","e6a343","8694a5","4b6489"],hide=new Set()'+tail
Path('detail.html').write_text(s,encoding='utf8')
test=Path('test8.js').read_text().split('for(const k of')[0].replace('K11H.html','detail.html')
Path('detail.js').write_text(test+"""for(let k of ['compact','open','explode']){els[k].onclick();cb();fs.writeFileSync('../K11'+k+'.rgba',im.data)}""")

