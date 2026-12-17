<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Paraxis · 第十轮局部复核</title><style>body{margin:3vw auto;background:#eff4f5;color:#11364b;font:16px/1.6 "Segoe UI","Microsoft YaHei",sans-serif;width:min(96%,1100px)}article{background:white;border-radius:14px;padding:2vw;margin-bottom:2vw}h1,h2{margin:0}header{display:flex;justify-content:space-between;border-top:4px solid;padding:10px}b{letter-spacing:.08em}section{display:grid;grid-template-columns:1fr 1fr;gap:1vw}canvas{width:100%;background:#f6fafb;border-radius:8px}p,a{color:#436477}i{display:inline-block;background:linear-gradient(to right,#234780,#219799,#f1ca50,#c54025);width:210px;height:12px}input{width:100%;accent-color:#087673}small{display:block}strong{color:#046969}table{width:100%;text-align:left}td,th{border-bottom:1px solid #ddd;padding:8px}output{font-size:1.5em}@media(max-width:680px){section{grid-template-columns:1fr}}</style>
<header><b>PARAXIS　/　M4-L　10</b><a href="REPORT.md">独立审核报告</a></header>
<article><h1>外缘加圆后，峰值回到眼肩</h1><p>同一 RS 分载，镜像 R1，ix 720。沿局部 z 方向叠看单元质心，按应力从低到高绘制。仅显示局部 y＝5～39 mm。点大小仅供辨认，未插值成表面应力。</p>
<section><div><b>Q　原外侧折线</b><canvas width="840" height="540" id="q"></canvas></div><div><b>R　R5 过渡</b><canvas width="840" height="540" id="r"></canvas></div></section>
0　<i></i>　125 MPa　　<strong>十字标记各自全件峰值</strong><small>横轴为 y 向右，纵轴为 x 向上，网格间距 5 mm。<a href="arm/patch.csv">局部体积统计</a> · <a href="arm/stress10.csv">网格对照</a></small></article>
<article><h2>回温过程中有多少组保持四站接触？</h2><p>滑动查看各整数温差下四档合计 416 组。下沉取该温差的组内峰值。接触站数不代表各站竖向力方向。</p><label>相对温差　<output id="t"></output><input id="temp" type="range" min="-60" max="10" value="-40"></label>
<table><thead><tr><th>110° 站每面增隙</th><th>四站接触</th><th>下沉峰值</th></tr></thead><tbody id="tab"></tbody></table><p>原件有 32 组在相邻样点之间经历短暂四站接触。<a href="warmSequence.csv">分段复核</a> · <a href="frame/step.csv">阶跃能量上界</a></p></article>
<script>
const [cloud,therm]=SERIES,$=s=>document.getElementById(s)
const color=[[35,71,128],[33,151,153],[241,202,80],[197,64,37]]
cloud.forEach((p,k)=>{
 let c=$(k?'r':'q').getContext('2d'),X=y=>30+(y-5)*22,Y=x=>500-(x-55)*10.6
 c.strokeStyle='#d5e1e5';c.lineWidth=1;c.font='18px sans-serif';c.fillStyle='#345366'
 for(let i=5;i<40;i+=5){c.beginPath();c.moveTo(X(i),15);c.lineTo(X(i),500);c.stroke();c.fillText(i,X(i),526)}
 for(let i=55;i<=100;i+=5){c.beginPath();c.moveTo(30,Y(i));c.lineTo(806,Y(i));c.stroke();c.fillText(i,0,Y(i))}
 for(let [x,y,v] of p){let u=Math.min(2.999,v*3/125),j=Math.floor(u);c.fillStyle='rgb('+color[j].map((a,n)=>Math.round(a+(u-j)*(color[j+1][n]-a))).join(',')+')';c.beginPath();c.arc(X(y),Y(x),4,0,2*Math.PI);c.fill()}
 let [x,y,v]=p.at(-1),a=X(y),b=Y(x);c.strokeStyle='#172536';c.lineWidth=3;c.beginPath();c.moveTo(a-17,b);c.lineTo(a+17,b);c.moveTo(a,b-17);c.lineTo(a,b+17);c.lineTo(a+75,b-88);c.stroke();c.fillStyle='#162c43';c.font='bold 25px sans-serif';c.fillText(v.toFixed(2)+' MPa',a+78,b-86)
})
function redraw(){let t=Number($('temp').value);$('t').textContent=t+' K';$('tab').innerHTML=therm.map((p,k)=>'<tr><td>'+['原厚顶','+0.070 mm','+0.080 mm'][k]+'</td><td>'+p[t+60][0]+' / 416</td><td>'+p[t+60][1].toFixed(3)+' mm</td></tr>').join('')}
$('temp').oninput=redraw;redraw()
</script></html>
