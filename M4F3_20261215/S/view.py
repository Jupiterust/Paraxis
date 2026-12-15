from pathlib import Path
import json
d=Path(__file__).parent
s=(d.parent.parent/'M4C_20261214/template.html.in').read_text('utf8')
s=s[:s.index('<header>')].replace('C12R 结构检查','M4-F3S 杆端集成').replace('53vh','56vh')+"""<header><div><b>PARAXIS　 /　 N16　 +　 M4-F3S</b><h1>输出轴与支承对照</h1></div><div>SolidWorks 2026　 /　 3 个固定姿态<br><small>按实际零件网格与装配变换显示 · 仅用于诊断</small></div></header>
<main><section><nav><button id=A>F2　原轴</button><button id=B class=on>F3S　双面座</button><button id=low>足端</button><button id=up class=on>曲柄</button><button id=full>整组</button></nav>
<canvas id=cv></canvas>
<nav><button id=L class=on>F0 左</button><button id=R>F0 右</button><button id=S>S1 右</button><button id=reset>复位</button></nav>
<div class=bar><small>拖动旋转 · 滚轮缩放 · 点击右侧色块切换显隐</small></div></section>
<aside><small>当前固定姿态的实体重叠记录</small><br><strong id=num>0 条</strong>
<div id=cap>正在加载装配。</div>
<div id=list style="margin:18px 0"></div>
<small>拖动可转动视角，点选可隐藏支座或曲柄查看轴系。复位恢复当前视图。</small>
<div class=tot>同一组冻结轴线</div><small>F2 版 75 件，F3S 版 79 件。网格取自 SolidWorks，只显示名义位置。</small></aside></main>
<footer>保留 14 mm 轴偏置与 24 mm 曲柄。未批准制造或承载。<span>2026.12.15　 /　 A1</span></footer>
<script>
const mesh=__MESH__,poses=__POSE__,labels=['碳管与接头','销轴与眼轴承','杆端叉座与曲柄','Pitch 轴与衬套','双耳上支座','载架与 Roll 轴系','足板与下叉耳','输出轴与垫圈','机壳与桥架','轮组与 CPE','双面支座与螺钉','外端限位件'],colors=['2c4b63','15aa9d','d3a948','487cb4','e97443','cf524d','749eab','a1b6c7','526d74','80959b','ba5b30','6a96ac'],hide=new Set(),el=s=>document.getElementById(s),canvas=el('cv'),ctx=canvas.getContext('2d');
let yaw=.78,pitch=.32,scale=1,drag=null,queue=false,variant='B',view='up',pose='L';
for(let i=0;i<labels.length;i++){let btn=document.createElement('button');btn.innerHTML='<span><i style="background:#'+colors[i]+'"></i>'+labels[i]+'</span><span>●</span>';btn.onclick=()=>{if(hide.has(i))hide.delete(i);else hide.add(i);btn.classList.toggle('off',hide.has(i));update()};el('list').appendChild(btn)}
function update(){if(!queue){queue=true;requestAnimationFrame(draw)}}
function draw(){queue=false;
let factor=Math.min(1.5,devicePixelRatio*1.5),w=canvas.width=Math.round(canvas.clientWidth*factor),h=canvas.height=Math.round(canvas.clientHeight*factor),im=ctx.createImageData(w,h),data=im.data,depth=new Float32Array(w*h).fill(-1e6);
el('num').textContent=__HITS__[variant+pose]+' 条';el('cap').textContent=variant=='B'?'双平面传扭，壳底让位 0.12 mm。名义换向空程 0.264°。':'圆柱轮毂，单钉支座，近端开口挡圈。';
const A=Math.cos(yaw),B=Math.sin(yaw),C=Math.cos(pitch),D=Math.sin(pitch),zoom=scale*(view=='full'?Math.min(w/430,h/580):Math.min(w/92,h/76)),mid=view=='full'?[-122,0,201]:view=='low'?[-4,0,0]:[-159,-70,254];
for(const [n,m,i] of poses[variant+pose]){
if(hide.has(i))continue;let v=mesh[n],col=parseInt(colors[i],16);
"""+s[s.index('for(let j=0;j<v.length'):s.index('function mode(')].replace('v[l+2]+dz','v[l+2]').replace('-mid+dx','-mid[0]').replace('1000*m[10]','1000*m[10]-mid[1]').replace('1000*m[11]','1000*m[11]-mid[2]')+"""
function show(){scale=1;yaw=view=='low'?.78:.78;pitch=.32;hide.clear();for(let i of (view=='full'?[]:view=='low'?[7,8,9,10,11]:[3,4,5,6,9]))hide.add(i);
document.querySelectorAll('#list button').forEach((b,i)=>b.classList.toggle('off',hide.has(i)));update()}
for(const group of [['A','B'],['low','up','full'],['L','R','S']])for(const name of group)el(name).onclick=()=>{for(let alt of group)el(alt).classList.toggle('on',alt==name);if(group[0]=='A')variant=name;else if(group[0]=='L')pose=name;else {view=name;show()}update()};
el('reset').onclick=show;window.onresize=update;show()
</script></html>"""
mesh={};poses={};hits={}
for key,folder in zip('AB',[d.parent.parent/'M4F_followup_20261215/CAD_102526',d/'CAD_110239']):
 p=folder
 for r in map(json.loads,(p/'events.jsonl').read_bytes().splitlines()):
  if r['op']=='assembly':
   cur=key+{'F0_L':'L','F0_R':'R','S1_R':'S'}[r['data']];poses[cur]=[]
  elif r['op']=='hits':hits[key+{'F0_L':'L','F0_R':'R','S1_R':'S'}[r['data']['stage'][-11:-7]]]=r['data']['n']
  elif r['op']=='position':
   a=r['data'];role=a['role'];n=a['id']
   if n not in mesh:mesh[n]=json.loads((p/(n+'.mesh.json')).read_bytes())
   a_id=n[2:] if n[:2] in ("G_","K_") else n
   i=11 if a_id=="E_retain" else 10 if a_id in ("E_support","E_bolt") else 0 if n in ("D_Seat","D_Bond","D_Tube") else 1 if n.startswith("D_") or a_id in ("E_pin","E_collar") else 2 if a_id in ("E_base","E_crank") else 3 if a_id in ("E_pitch","E_flange","E_pcap") else 4 if role=="portal" else 5 if role.startswith(("roll","carrier","rcap")) else 6 if role=="footplate" else 7 if a_id in ("E_lock","E_shaft","E_retain","E_washer") else 8 if role.startswith("N") or role=="bridge_cross" else 9
   poses[cur].append([n,a['real'],i])
assert set(hits)==set(poses) and len(hits)==6
assert all(len(v)==(75 if k[0]=='A' else 79) for k,v in poses.items())
s=s.replace('__HITS__',json.dumps(hits))
for name,v in [('__MESH__',mesh),('__POSE__',poses)]:s=s.replace(name,json.dumps(v,separators=(',',':')))
(d/'F3S.html').write_text(s,encoding='utf8')

