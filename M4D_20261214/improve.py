from pathlib import Path
w=Path(__file__).parent
s=(w/'sweep.py').read_text()
s=s.replace('m,vert=model(n)',"""if cad.name=='CAD_215942':n={'AA2_pitch_pin':'B_short_pitch','AA2_upstream_seat':'B_short_seat'}.get(n,n)
  m,vert=model(n)""")
s=s.replace("if g==h and g=='sole' and (n.startswith('D_') and o.startswith('D_')) and t[:2]==u[:2]:continue","""if g==h and g=='sole' and (n.startswith('D_') and o.startswith('D_')) and t[:2]==u[:2]:
   stats['sole_rigid']=stats.get('sole_rigid',0)+1;continue""")
s=s.replace("stats={};result=[];warn=[];hostpairs=0","stats={};result=[];warn=[];focused=[]")
s=s.replace("if lower-movement>3:", """if lower-movement>3 and not (t in ['CPE_seat','Pitch_axis'] and o in ['D_Tube','D_Seat','D_Bond']):""")
s=s.replace("if family not in best", """if t in ('Pitch_axis','CPE_seat') and o in ('D_Tube','D_Seat','D_Bond'):focused.append(row)
  if family not in best""")
s=s.replace("('mesh_review',warn)","('mesh_review',warn),('focus',focused)").replace("(d/(name+'.csv'))","(cad/(name+'.csv'))").replace("(d/'mesh_count.json')","(cad/'mesh_count.json')")
s=s.replace("print(stats,", "assert sum(stats.values())==38*2278\nprint(stats,")
(w/'mesh.py').write_text(s)
