from pathlib import Path
import json
d=Path(__file__).parent
s=(d.parent/'M4C_20261214/template.html.in').read_text('utf8')
s=s[:s.index('<header>')].replace('C12R 结构检查','M4-D 杆端集成').replace('53vh','56vh')+"""<header><div><b>PARAXIS　 /　 N16　 +　 M4-D</b><h1>杆端与 Pitch 支承</h1></div><div>SolidWorks 2026　 /　 3 个固定姿态<br><small>按实际零件网格与装配变换显示 · 仅用于诊断</small></div></header>
<main><section><nav><button id=A class=on>A　原宿主</button><button id=B>B　让位试案</button><button id=low class=on>足端</button><button id=up>曲柄</button><button id=full>整组</button></nav>
<canvas id=cv></canvas>
<nav><button id=L class=on>F0 左</button><button id=R>F0 右</button><button id=S>S1 右</button><button id=reset>复位</button></nav>
<div class=bar><small>拖动旋转 · 滚轮缩放 · 点击右侧色块切换显隐</small></div></section>
<aside><small>新杆端相关的实体重叠记录</small><br><strong id=num>6 条</strong>
<div id=cap>左二杆与 Pitch 销、上游座相交。</div>
<div id=list style="margin:18px 0"></div>
<small>默认显示冲突通道与两件宿主。切换整组可显示全部 68 个实例。显隐不影响检测结果。</small>
<div class=tot>每套另有 31 条宿主间重叠</div><small>让位试案改变了支承包络，强度与装配尚未确认。</small></aside></main>
<footer>模型 A 和 B 采用相同杆端与眼心。计算系 Y 负端试让位，禁止据此修改冻结样机。<span>2026.12.14　 /　 A1</span></footer>
<script>
const mesh=__MESH__,poses=__POSE__,labels=['碳纤维管','接头与胶层','销轴与轴承','叉形曲柄与足座','Pitch 销','CPE 上游座','另一通道','足板、足座与载架','驱动与近远支承','CPE 与轮组'],colors=['2c4b63','15aa9d','d3a948','487cb4','e97443','cf524d','749eab','a1b6c7','526d74','80959b'],hide=new Set(),el=s=>document.getElementById(s),canvas=el('cv'),ctx=canvas.getContext('2d');
let yaw=.78,pitch=.32,scale=1,drag=null,queue=false,variant='A',view='low',pose='L';
for(let i=0;i<10;i++){let btn=document.createElement('button');btn.innerHTML='<span><i style="background:#'+colors[i]+'"></i>'+labels[i]+'</span><span>●</span>';btn.onclick=()=>{if(hide.has(i))hide.delete(i);else hide.add(i);btn.classList.toggle('off',hide.has(i));update()};el('list').appendChild(btn)}
function update(){if(!queue){queue=true;requestAnimationFrame(draw)}}
function draw(){queue=false;
let factor=Math.min(1.5,devicePixelRatio*1.5),w=canvas.width=Math.round(canvas.clientWidth*factor),h=canvas.height=Math.round(canvas.clientHeight*factor),im=ctx.createImageData(w,h),data=im.data,depth=new Float32Array(w*h).fill(-1e6);
el('num').textContent=variant=='A'?'6 条':'0 条';el('cap').textContent=variant=='B'?'Pitch 销缩短 12 mm，上游座收进 13 mm。':(pose=='L'?'左二杆':'右一杆')+'与 Pitch 销、上游座相交。';
const A=Math.cos(yaw),B=Math.sin(yaw),C=Math.cos(pitch),D=Math.sin(pitch),zoom=scale*(view=='full'?Math.min(w/430,h/580):Math.min(w/94,h/80)),mid=view=='full'?[-122,0,201]:view=='low'?[-6,-31,-4]:[-153,-54,253];
for(const [n,m,i] of poses[variant+pose]){
if(hide.has(i))continue;let v=mesh[n],col=parseInt(colors[i],16);
"""+s[s.index('for(let j=0;j<v.length'):s.index('function mode(')].replace('v[l+2]+dz','v[l+2]').replace('-mid+dx','-mid[0]').replace('1000*m[10]','1000*m[10]-mid[1]').replace('1000*m[11]','1000*m[11]-mid[2]')+"""
function show(){scale=1;yaw=view=='low'?.78:.48;pitch=.32;hide.clear();for(let i of (view=='full'?[]:view=='low'?[6,7,8,9]:[4,5,6,7,9]))hide.add(i);
document.querySelectorAll('#list button').forEach((b,i)=>b.classList.toggle('off',hide.has(i)));update()}
for(const group of [['A','B'],['low','up','full'],['L','R','S']])for(const name of group)el(name).onclick=()=>{for(let alt of group)el(alt).classList.toggle('on',alt==name);if(group[0]=='A')variant=name;else if(group[0]=='L')pose=name;else {view=name;show()}update()};
el('reset').onclick=show;window.onresize=update;show()
</script></html>"""
mesh={};poses={}
for key,folder in zip('AB',['CAD_215320','CAD_215942']):
 p=d/folder
 for r in map(json.loads,(p/'events.jsonl').read_bytes().splitlines()):
  if r['op']=='assembly':
   cur=key+{'F0_L':'L','F0_R':'R','S1_R':'S'}[r['data']];poses[cur]=[]
  elif r['op']=='position':
   a=r['data'];role=a['role'];n=a['id']
   if n not in mesh:mesh[n]=json.loads((p/(n+'.mesh.json')).read_bytes())
   other=role.startswith('N1' if cur[1]=='L' else 'N2')
   i=6 if other else 4 if role=='Pitch_axis' else 5 if role=='CPE_seat' else 0 if n=='D_Tube' else 1 if n in ['D_Seat','D_Bond'] else 3 if n in ['D_Crank','D_Base'] else 2 if n.startswith('D_') else 8 if role.startswith('N') else 9 if role in ['CPE','CPE_other','wheel','hub','bridge_cross'] else 7
   poses[cur].append([n,a['real'],i])
assert all(len(x)==68 for x in poses.values())
for name,v in [('__MESH__',mesh),('__POSE__',poses)]:s=s.replace(name,json.dumps(v,separators=(',',':')))
(d/'M4D.html').write_text(s,encoding='utf8')
