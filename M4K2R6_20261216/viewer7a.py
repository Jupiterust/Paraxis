from merge7 import *
s=(P/'K02E.html').read_text(encoding='utf8')
pre,post=s.split('const mesh=');post=post.split(',cent={}')[1]
pre=pre.replace("Q1_K02E2","Q1_K012").replace("K02E","K07A").replace("球面输出臂与双路轴系","局部座环、六辐条与独立拉接").replace("原 L2 / L3 仅供叠加冲突定位，默认隐藏。橙色为 C 外臂，绿色为 C 内臂。","单击图例隐藏部件。红色为假设线束，深灰螺钉仅建外露段。按输出面 +0.5 试配，螺纹与插拔待证。")
post=post.replace("hide.add(3);hide.add(1);if(view=='roots'){hide.add(2);hide.add(0)}","").replace('双衬套宽 14 mm · 条件候选','J2 / J4 跨距 20 mm · 试装').replace('w/300,h/240','w/380,h/310').replace('[44,34,0]','[25,20,0]').replace('yaw=-.26;pitch=.18','yaw=-.52;pitch=.54')
post=',labels='+json.dumps(['磁编码器','打印余壳','输出法兰','原固定板','C 外臂','C 内臂','D 输出臂','OC 梁','轴座','销、套及止推','C 输入臂','D 输入臂','机身接面及螺头','线束假设','螺钉外露段','座环与六辐条','套管及拉紧件'],ensure_ascii=False)+",colors=['228271','667589','c2a043','344653','d6752f','088c84','4c73a8','899fa4','404862','dda438','e6a36a','975372','bd8734','df275c','313b49','91a9c4','543018'],hide="+post.split(',hide=')[1]
parts=view6()
p6=get('light/P7A.step')
for n in '1234':
 parts['M'+n+'_2']=p6[1]
 parts['X'+n]=p6[0]
 parts['Y'+n]=g.compound(p6[2:])
def trans6(t,side,a):
 T=transforms(t,side,a)
 for n in '1234':
  T['X'+n]=T['Y'+n]=T['M'+n+'_2']
 return T
def alias(k):return 'motor'+k[-1] if k[0]=='M' else k
def idx(k):
 if k[0] in "XY":return 15+int(k[0]=="Y")
 if k[0] in 'RWS':return 12+'RWS'.index(k[0])
 if k[0]=='M':return [2,3,1,0][int(k[-1])]
 if k[0]=='B':return 10 if k[1]=='C' else 11
 if k[0]=='A':return 6 if k[1]=='D' else int(k[2])+2
 return 7 if k=='C_beam' else 8 if 'monobloc' in k else 9
m={alias(k):g.mesh(v) for k,v in parts.items() if k[0]!='M' or k[1]=='1'}
poses={}
for j,(scene,t) in enumerate(scenes.items()):
 for side in 'LR':
  o,R,_=frame(t,side);arr=[]
  for k,T in trans6(t,side,parts).items():
   u=R.T@T[:3,:3];p=R.T@(T[:3,3]-o)
   arr.append([alias(k),u.T.flatten().tolist()+(p*.001).tolist(),idx(k)])
  poses['V'+str(j)+side]=arr
Path('K07A.html').write_text(pre+'const mesh='+json.dumps(m,separators=(',',':'))+',poses='+json.dumps(poses,separators=(',',':'))+',cent={}'+post,encoding='utf8')
q=(P/'viewE_test.js').read_text().replace('K02E.html','K07A.html').replace('../k02.rgba','../k07a.rgba')
q=q.replace("fs.writeFileSync('../k07a.rgba',im.data)","{fs.writeFileSync('../k07a.rgba',im.data);for(let i of [0,1,2,3,12,13,15,16])group[i].onclick();cb();fs.writeFileSync('../k07aopen.rgba',im.data)}")
Path('test7a.js').write_text(q)
Path('render.js').write_bytes((P/'render.js').read_bytes())
