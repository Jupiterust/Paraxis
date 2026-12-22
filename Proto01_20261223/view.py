from pathlib import Path
import csv,json
def take(f,keys):
 with open(f+'.csv',encoding='utf-8-sig')as h:return [[r[k] for k in keys.split()]for r in csv.DictReader(h)]
d=[
 ['制造前','编号 节点 责任建议 范围 需交付 未解决前的限制 关联',take('release','编号 节点 责任建议 范围 应交付的证据 未解决前的限制 关联系统')],
 ['机械','编号 部位 候选 证据边界 加工前停点',take('mech/parts','编号 部位 候选 证据与边界 加工前停点')],
 ['95 位差异','位置 原序 名称 变化 处置 依据',take('delta','id index0 name review action delta_source')],
 ['验证准备','编号 对象 前置 原始通道 复核 停止条件 状态',take('bench/tests','id item requires raw_channels review hold_or_stop status')],
 ['历史核销','原表 行号 键 事项 原状态 归类 另见',take('legacy','source row1 key item original review alias')],
 ['回放','工况 扰动mm/s 峰轴 峰速rpm 拍号 恢复峰比 超差拍 右弱侧N 早峰μJ 晚峰μJ',take('control','code dv_mm_s peak_axis hip_rpm tick recovery over_track_ticks weak_R_N earlyRM3_uJ lateRM3_uJ')]]
for r in d[-1][2]:
 for k in [1,3,5,7,8,9]:
  if r[k]:r[k]=f'{float(r[k]):.3f}'
Path('Proto01.html').write_text("""<!DOCTYPE html><html lang="zh"><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Paraxis · Proto01 工程冻结审查</title><style>
*{box-sizing:border-box}body{margin:0 auto;max-width:1320px;padding:26px 4vw;background:#f3f5f5;color:#152c39;font:15px/1.65 system-ui,'Microsoft Yahei',sans-serif}header{display:flex;justify-content:space-between;flex-wrap:wrap;letter-spacing:.08em;font-weight:650}b{color:#984222}h1{font-size:clamp(22px,4vw,35px);margin:22px 0 4px}section{background:#17364a;color:white;padding:18px 22px;border-radius:12px;margin:18px 0}section small{color:#b6d9de}article{display:flex;flex-wrap:wrap;gap:8px 32px}strong{display:block;font-size:24px;font-variant-numeric:tabular-nums}a{color:#08685d;margin-right:14px}button,input{font:inherit;color:inherit;border:1px solid #b5c9ce;background:white;padding:7px 12px;border-radius:7px;cursor:pointer}button.on{background:#08786f;color:white;border-color:transparent}nav,aside{display:flex;flex-wrap:wrap;gap:7px;align-items:center;margin:12px 0}aside{justify-content:space-between}input{cursor:text;width:min(100%,350px)}main{overflow:auto;max-height:58vh;border-radius:8px;background:white}table{border-collapse:collapse;font-size:14px;min-width:900px;width:100%}th{position:sticky;top:0;background:#dce9eb;white-space:nowrap;text-align:left}td,th{padding:10px 12px;border-bottom:1px solid #dde5e8;vertical-align:top}td{min-width:68px;max-width:320px;overflow-wrap:anywhere}td:first-child{font-weight:600;color:#11615a}tbody tr:hover{background:#eff9f8}footer{font-size:13px;color:#526873;margin-top:14px}
</style><header><span>PARAXIS　/　PROTO 01　　2026.12.23</span><b>Joint28 已冻结　·　Joint29 暂缓　·　未放行制造</b></header>
<h1>整机候选与样机验证准备</h1>先核共用右 M3，分开验证足踝风路与动力。八项放行条件仍待闭合，实测 0 项。
<section><small>Joint28　/　T48　/　−85 mm/s　/　两拍外环延迟　/　点选切换架构</small>
<nav id="plans"></nav><article id="metrics"></article><small id="info"></small></section>
<a href="REPORT.md">独立审核</a><a href="configuration.csv">813 位清单</a><a href="bench/run_template.csv">采集模板</a><a href="../M5F4_20261218/M5F4.html">宿主三维 · 选 A85</a><a href="../Joint28_20261223/Joint28.html">传动示意 · AB</a><a href="../../Paraxis_N16_LR_20261222/08_handoff/LR35_v1/public/LR35_3D.html">LR35 三维</a>
<nav id="tabs"></nav><aside><input aria-label="查找" placeholder="筛选当前表，例如 C2、轴承、B08" id="search"><span id="count"></span></aside>
<main><table><thead></thead><tbody></tbody></table></main>
<footer>上方架构切换只影响指标卡，回放表保留两案。空白为未知或不适用。峰值动能为仿真代理，恢复峰比目标 ≤1。三维链接依赖原工程目录，分别展示历史局部版本，未合并为制造模型。</footer>
<script>
const data=DATASET, $=id=>document.getElementById(id);let page=0;
function buttons(id,labels,select){let bs=labels.map((t,i)=>{let b=document.createElement('button'); b.textContent=t;$(id).appendChild(b);b.onclick=()=>{bs.forEach(x=>x.className='');b.className='on';select(i)};return b});bs[0].onclick()}
buttons('plans',['统一 27','Pair＋S53'],i=>{let r=data[5][2].find(r=>r[0]===(i?'Pair_main28P8':'U27_main28U8'));
$('metrics').innerHTML=['髋峰速 rpm','恢复峰比','超差拍 / 4170','右弱侧 / 约 24.71 N','右 M3 晚峰 μJ'].map((t,j)=>'<div><small>'+t+'</small><strong>'+r[[3,5,6,7,9][j]]+'</strong></div>').join('');
$('info').textContent=r[0]+'　·　峰速轴 '+r[2]+'　·　各 55 组中有 '+(i?46:1)+' 组超过 349 rpm 目录参考点，不能据此认定实机超速。'})
function draw(){let [,h,rows]=data[page],q=$('search').value.trim().toLowerCase(),a=rows.filter(r=>r.join(' ').toLowerCase().includes(q));$('count').textContent=a.length+' / '+rows.length+' 条';for (let t of ['thead','tbody']){let el=document.querySelector(t); el.replaceChildren();(t=='thead'?[h.split(' ')]:a).forEach(r=>{let tr=document.createElement('tr');r.forEach(v=>{let c=document.createElement(t=='thead'?'th':'td');c.textContent=v;tr.appendChild(c)});el.appendChild(tr)})}document.querySelector('main').scrollTop=0}
buttons('tabs',data.map(r=>r[0]),i=>{page=i;$('search').value='';draw()});$('search').oninput=draw
</script></html>""".replace('DATASET',json.dumps(d,ensure_ascii=False).replace('<',r'\u003c')),encoding='utf-8')

