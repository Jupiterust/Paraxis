from assemblyE import *
s=(K/'Upper.html').read_text(encoding='utf8')
before,after=s.split('const mesh=');after=after.split(',cent={}',1)[-1]
a,b=local()
m=json.loads((base/'meshE.json').read_bytes())
poses={}
for j,(scene,t) in enumerate(scenes.items()):
 for side in 'LR':
  o,R,th=frame(t,side)
  i='V'+str(j)+side;poses[i]=[]
  def add(k,Y,idx):
   u=R.T@Y[:3,:3];p=R.T@(Y[:3,3]-o)
   poses[i].append([k,u.T.flatten().tolist()+(p*.001).tolist(),idx])
  for k in roles:
   if k[0]!=side and k[0]!='B':continue
   m[k]=meshes[k].round(5).flatten().tolist()
   add(k,xf(rot(t,k),t[k][9:12]*1000),0 if k[0]=='B' else 1 if '.M' in k else 2 if k.endswith(('L1','L4')) else 3)
  for k,T in matrices(t,side,a,b).items():
   add(k,T,4 if k=='L2' else 5 if k=='L3' else 6 if k in a else 7 if k=='C_beam' else 8 if 'monobloc' in k else 9 if '_b' in k else 10 if 'thrust' in k else 11)
after=after.split(',labels=')[0]+',labels='+json.dumps(['髋基准','电机占位','L1 / L4','原 L2 / L3 对照','C 外臂 · 82–96','C 内臂 · 66–80','D 双臂','OC Ø22/19','一体轴座','14 mm 衬套','隔环','止推与防脱'],ensure_ascii=False)+",colors=['859caa','546887','507a91','ce4440','d6752f','088c84','4c73a8','9aabae','45576b','e9b244','979e3f','b73956'],hide="+after.split(',hide=')[1]
s=before+'const mesh='+json.dumps(m,separators=(',',':'))+',poses='+json.dumps(poses,separators=(',',':'))+',cent={}'+after
for x,y in [('M4-K　','M4-K2　'),('K01','K02'),('DP04','DP05'),('双路轴系','球面输出支承'),('69 / 93','73 / 89'),('两路 J3 支承与上游承力杆','球面输出臂与双路轴系'),('D_shaft','D_monobloc'),('黄色为过渡路线示意，不是承载截面。','橙色为 C 外臂，绿色为 C 内臂。'),('支承错开 24 mm · 不含连接强度证明','双衬套宽 14 mm · 条件候选'),('if(i==5)b.style=\'display:none\'',''),('yaw=-.45;pitch=.86','yaw=-.26;pitch=.18'),('w/292,h/260','w/300,h/240'),('[20,30,0]','[44,34,0]')]:s=s.replace(x,y)
s=s.replace('K02','K02E').replace('69 / 93','73 / 89').replace('支承错开 24 mm','实际衬套中心距 16 mm')
Path('K02E.html').write_text(s,encoding='utf8')
q=(K/'upper_test.js').read_text().replace('Upper.html','K02E.html').replace("k=='V0L'","k=='V0L'").replace('../upper.rgba','../k02.rgba')
Path('viewE_test.js').write_text(q)

