from pathlib import Path
d=Path(__file__).parent
s=(d.parent/'M4D_20261214/view.py').read_text('utf8')
s=s.replace('M4-D','M4-E').replace('M4D.html','M4E.html').replace('杆端与 Pitch 支承','双耳支承与传动连接').replace('A　原宿主','A　首版').replace('B　让位试案','R　修订版').replace('id=A class=on','id=A').replace('id=B>','id=B class=on>').replace("variant='A'","variant='B'")
s=s.replace('新杆端相关的实体重叠记录','当前固定姿态的实体重叠记录').replace('6 条','4 条').replace('左二杆与 Pitch 销、上游座相交。','正在加载装配。')
s=s[:s.index('默认显示')]+'''拖动可转动视角，点选可隐藏支座或曲柄查看轴系。复位恢复当前视图。</small>
<div class=tot>同一组冻结轴线</div><small>首版 77 件，修订版 81 件。网格取自 SolidWorks，只显示名义位置。</small></aside></main>
<footer>保留 14 mm 轴偏置与 24 mm 曲柄。未批准制造或承载。'''+s[s.index('<span>2026'):]
s=s[:s.index('labels=[')]+"""labels=['碳管与接头','销轴与眼轴承','杆端叉座与曲柄','Pitch 轴与衬套','双耳上支座','载架与 Roll 轴系','足板及螺钉','轴、挡圈与垫圈','机壳与近远支承','轮组与 CPE'],"""+s[s.index('colors=['):]
s=s[:s.index("el('num').textContent")]+"""el('num').textContent=variant=='A'?'4 条':'0 条';el('cap').textContent=variant=='B'?'绕轮转接外移，两处轴向限位。':'主轮与绕轮段相交，近支承缺轴向限位。';
"""+s[s.index('const A=Math.cos'):]
s=s.replace('[-6,-31,-4]','[-4,0,0]').replace('[-153,-54,253]','[-157,-68,253]').replace('w/94,h/80','w/124,h/101').replace('[6,7,8,9]:[4,5,6,7,9]','[7,8,9]:[3,4,5,6,9]').replace('CAD_215320','CAD_223217').replace('CAD_215942','CAD_223704')
s=s[:s.index('   other=')]+'''   a_id=n.removeprefix("R_")
   i=0 if n in ("D_Seat","D_Bond","D_Tube") else 1 if n.startswith("D_") else 2 if a_id in ("E_base","E_crank") else 3 if a_id in ("E_pitch","E_flange") else 4 if role=="portal" else 5 if role.startswith(("roll","carrier")) else 6 if role=="footplate" or "bolt" in role else 7 if a_id in ("E_lock","E_shaft","E_retain","E_washer") else 8 if role.startswith("N") or role=="bridge_cross" else 9
'''+s[s.index('   poses[cur].append'):]
s=s.replace('len(x)==68','len(x) in (77,81)')
(d/'view.py').write_text(s,encoding='utf8')
