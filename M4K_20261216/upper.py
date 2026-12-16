from src import *
s=(base/'K01.html').read_text(encoding='utf8')
m=json.loads(s.split('const mesh=')[1].split(',poses=')[0]);a=json.loads(s.split(',poses=')[1].split(',cent=')[0])
s=s.split('const mesh=')[0]+'const mesh=DATA,cent='+s.split(',cent=')[1]
m={k:m[k] for k,_,_ in a['C'][-19:]};poses={};nav=''
def rot(t):
 c,h=math.cos(t),math.sin(t);return np.array([[c,-h,0],[h,c,0],[0,0,1]])
def mat(R,o):return R.T.flatten().tolist()+(o*.001).tolist()
for j,(name,t) in enumerate(scenes.items()):
 for side in 'LR':
  o,R,th=frame(t,side)
  i='V'+str(j)+side;poses[i]=[];nav+='<button id='+i+(' class=on' if i=='V0L' else '')+'>'+name+' '+side+'</button>'
  for k in roles:
   if k[0]!=side and k[0]!='B':continue
   m[k]=meshes[k].round(5).flatten().tolist()
   idx=0 if k[0]=='B' else 1 if '.M' in k else 2 if k.endswith(('L1','L4')) else 3
   poses[i].append([k,mat(R.T@t[k][:9].reshape(3,3).T,R.T@(t[k][9:12]*1000-o)),idx])
  for k,_,idx in a['C'][-19:]:
   U=rot(0 if k[0]=='C' else th)
   poses[i].append([k,mat(U@np.diag([-1.,-1.,1.]),U[:,0]*(381.29542519976 if k[0]=='C' else 150)),idx-19])
  for b in csv.DictReader(open('bridge_pose.csv',encoding='utf-8-sig')):
   if b['scene']!=name or b['side']!=side:continue
   u=np.array([float(b[k]) for k in 'xyz']);v=u.copy();v[0]=float(b['s']);v[1:]*=11/24
   f=u-v;f/=np.linalg.norm(f);g=np.cross(f,[1,0,0]);g/=np.linalg.norm(g);h=np.cross(f,g)
   def ring(p):return [p+4*(g*math.cos(t)+h*math.sin(t)) for t in np.linspace(0,2*math.pi,15)]
   r,q=ring(u),ring(v);k=i+b['k'];m[k]=np.array([[r[l],r[l+1],q[l],q[l],q[l+1],r[l+1]] for l in range(14)]).flatten().tolist()
   poses[i].append([k,mat(rot(0 if b['arm']=='C' else th),np.zeros(3)),4])
s=s.split('<main>')[0]+'''<main><section><nav>'''+nav+'''</nav><canvas id=cv></canvas>
<nav><button id=roots>轴系</button><button id=full>全景</button><button id=side>正视</button><button id=reset>复位</button></nav></section>
<aside><small>OC 与 OD 夹角</small><br><strong id=num></strong><div id=cap></div><div id=list></div></aside></main>
<footer>O 为局部原点，OC 水平向右。拖动旋转，滚轮缩放。原 L2 / L3 仅供叠加冲突定位，默认隐藏。黄色为过渡路线示意，不是承载截面。仅显示所选侧。</footer>
<script>const mesh=DATA,cent={}'''+',labels='+json.dumps(['髋参考','电机','L1 / L4','旧 L2 / L3 · 冲突对照','接臂路线','预留','OC 与座','C 插头','空心轴','衬套','拟建耳环','止推占位'],ensure_ascii=False)+''',colors=['a1a9b0','566f88','25779c','c73c37','f9b30c','eeefff','af442b','34845d','364a88','8d7095','078f7c','a52a4a'],hide='''+s.split(',hide=')[1]
s=s.replace("view='full',pose='C'","view='roots',pose='V0L'").replace('DP　418.504 mm','J3　69 / 93 mm').replace('CP10C　＋　PE07　 /　 三组名义定位','K01　 /　 11 构型 · 双侧')
s=s.split("el('num').textContent")[0]+"""el('num').textContent=(Math.acos(-poses[pose].find(x=>x[0]=='D_shaft')[1][0])*180/Math.PI).toFixed(2)+'°'
el('cap').textContent='支承错开 24 mm · 不含连接强度证明'
const a=[0,0,0],at=t=>a;
const A=Math.cos(yaw)"""+s.split("const A=Math.cos(yaw)")[1]
s=s.replace('full:[213,88,0]','full:[130,20,0]').replace('side:[213,90,0]','side:[110,20,0]').replace("poses[pose].find(x=>x[0]=='C_fork')[1].slice(0,3).map(x=>x*381.2954)","[20,30,0]").replace('w/295,h/235','w/292,h/260').replace('w/865,h/635','w/640,h/490')
s=s.split('function show()')[0]+"""function show(){scale=1;yaw=-.45;pitch=.86;hide.clear();hide.add(3);hide.add(1);if(view=='roots'){hide.add(2);hide.add(0)}if(view=='side'){yaw=0;pitch=1.57}
document.querySelectorAll('#list button').forEach((b,i)=>{b.classList.toggle('off',hide.has(i));if(i==5)b.style={display:'none'}});update()}
for(const group of [['full','roots','side'],Object.keys(poses)])for(const name of group)el(name).onclick=()=>{for(let alt of group)el(alt).classList.toggle('on',alt==name);if(name.startsWith('V'))pose=name;else view=name;show()};
el('reset').onclick=show;window.onresize=update;show()
</script></html>"""
s=s.replace("b.style={display:'none'}","b.style='display:none'").replace('DATA',json.dumps(m,separators=(',',':'))+',poses='+json.dumps(poses,separators=(',',':')))
Path('Upper.html').write_text(s,encoding='utf8')
q=Path('view_check.js').read_text().split("const v='C'")[0].replace('K01.html','Upper.html')+"""for(const k of """+json.dumps(list(poses))+""")for(const zoom of ['roots','full','side']){
els[k].onclick();els[zoom].onclick();cb();let pixels=0;for(let i=3;i<im.data.length;i+=4)if(im.data[i])pixels++;
if(pixels<1200||!(parseInt(els.num.textContent)>0))throw Error(k+zoom)
if(k=='V0L'&&zoom=='roots')fs.writeFileSync('../upper.rgba',im.data)}
console.log('66 renders OK')"""
Path('upper_test.js').write_text(q,encoding='utf8')
