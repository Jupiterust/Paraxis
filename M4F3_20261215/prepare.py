from pathlib import Path
d=Path(__file__).resolve().parent;f=d.parent/'M4F_followup_20261215'
def read(n):return (f/n).read_text('utf8')
def write(n,s):(d/n).write_text(s,'utf8')
s=read('audit2.py')
s=s[:s.index('for key,root')]+"""for key,root,cad,prefix,N in [('F2',f,f/'CAD_102526','G_',75),('F3',d,d/'CAD_104850','H_',79)]:
"""+s[s.index(' assert (root/'):];s=s.replace("if key=='F2' and not poly:","if not poly:").replace("f=d.parent/'M4F_20261214'","f=d.parent/'M4F_followup_20261215'").replace(' assert len(op[\'position\'])',""" assert len(list(cad.glob('*.STEP')))==2 and len(op['save'])==25
 assert all(Path(x['file']).parent==cad for x in op['readback'])
 assert len(op['position'])""")
s=s[:s.index(" if key=='F':shaftV=")]+""" if key=='F3':
  A=2*(4.55*math.sqrt(36-4.55**2)+36*math.asin(4.55/6))
  shaftV=pi*(6.8**2*3.4+4.5**2*26.14-2.85**2*32.5-2.5**2*10.5)+A*13.46
  assert abs(g['E_retain']/2-(pi*(2.5**2*8.1+6.7**2*2)-6*1.3*.95)*.00785)<1e-6
  assert abs(g['E_washer']/2-2*pi*(6.8**2-4.56**2)*.00785)<1e-6
"""+s[s.index(" else:shaftV="):]
s=s.replace('pid=op','per_foot_hardware=sum(g.values()),cases=g["E_case"],pid=op')
write('audit.py',s)
write('screen.py',read('screen.py').replace('G_E_', 'H_E_').replace("n='G_'+n","n='H_'+n").replace('38*2775','38*3081').replace('len(data)==75','len(data)==79'))
write('sole.py',read('sole.py').replace("d.parent/'M4F_20261214/CAD_225809/F_E_footplate.mesh.json',d/'CAD_102526/G_E_footplate.mesh.json'","d/'CAD_104850/H_E_footplate.mesh.json'"))
s=read('view.py').replace('M4-F2','M4-F3').replace('F　原轴','F2　原轴').replace('F2　改轴','F3　双面座').replace('F 版 77 件，F2 版 75 件','F2 版 75 件，F3 版 79 件').replace('轴、挡圈与垫圈','轴、限位件与垫圈').replace('原轴采用双槽限位，支承采用单螺钉。','圆柱轮毂，单钉支座，近端开口挡圈。').replace('取消内槽，改用轴肩和加厚轴段，近远支承增加侧壁。','双平面传扭，双钉支座，外端限位盖。').replace("d.parent/'M4F_20261214/CAD_225809',d/'CAD_102526'","d.parent/'M4F_followup_20261215/CAD_102526',d/'CAD_104850'").replace('("G_","F_")','("G_","H_")').replace('F2.html','F3.html').replace('mesh={};poses={}','mesh={};poses={};hits={}').replace("  elif r['op']=='position':","  elif r['op']=='hits':hits[key+{'F0_L':'L','F0_R':'R','S1_R':'S'}[r['data']['stage'][5:-7]]]=r['data']['n']\n  elif r['op']=='position':").replace("variant=='A'?'0 条':'0 条'","__HITS__[variant+pose]+' 条'").replace('assert all(len(x) in (77,75) for x in poses.values())',"""assert set(hits)==set(poses) and len(hits)==6
assert all(len(v)==(75 if k[0]=='A' else 79) for k,v in poses.items())
s=s.replace('__HITS__',json.dumps(hits))""").replace('w/124,h/101','w/115,h/87')
write('view.py',s)

