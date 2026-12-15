from pathlib import Path
d=Path(__file__).parent;e=d.parent/'M4E_20261214'
s=(e/'audit.py').read_text()
s=s[:s.index(' def tot(')].replace("enumerate([d/'CAD_223217',d/'CAD_223704'])","[(1,d/'CAD_225809')]").replace("'improved.cs' if i else ","").replace('count=81 if i else 77','count=77').replace("'R_'","'F_'").replace("'V_fork'","'V_Pin'")
s+=r'''
 pi=math.pi
 # Ear volume above the plate. U charged through x=9.2 where the bridge starts.
 def ear(length):return 2*2.2*(9.5*length+pi*4.75**2/2-pi*2**2)*.0027
 V=ear(12);U=ear(9.2)
 assert abs(g['E_footplate']-2*V-(73136.13327954877+8*pi*(1.65**2*5+3.1**2*3)-20*32*.4)*.0027)<1e-6
 for name,vol in dict(E_shaft=pi*(6.3**2*3.4+5.5**2*13.4+3.9**2*26.2-(3.9**2-3.55**2)*1.8-2.2**2*43),E_pin=pi*(4*16-(4-1.7**2)*1.2-.8**2*16),E_collar=pi*(2.6**2-4)*2.08).items():
  assert abs(mass[name]-vol*(.0027 if name=='E_collar' else .00785))<1e-6
 core=(sum(v for k,v in g.items() if k.startswith('D_'))+g['E_pin']+g['E_collar'])/2
 rod=core+V+U+1.204297
 shaft=g['E_shaft']/2
 crank=sum(g['E_'+k] for k in ['crank','lock','retain','washer'])/2-U
 br=sum(g['E_'+k] for k in ['support','bridge_cross','bolt'])
 N=2*(220+rod+crank)+110
 uncertain=rod+.05*g['D_Tube']/2+2*.08
 plates=g['E_footplate']-2*V
 retain=sum(g['E_'+k] for k in ['roll','rcap','rollb','pitch','pcap','flange','portal','carrier'])
 stat.update(U=U,V=V,core=core,rod=rod,rod_high=uncertain,crank=crank,shaft=shaft,bridge_known=br,plate_with_posts=plates,retained=retain,group220=N,group220_external=N+2*shaft,group250=N+60,inc_limit=220+(650-N)/2,exc_limit=220+(650-N)/2-shaft)
 # independent sum: include all actual N16 items once
 parts=sum(g.values())-g['E_footplate']-retain-g['E_CPE']-g['AA2_main_tire']-g['AA2_hub']-g['E_case']-br
 assert abs(parts+2*(V+1.204297+220)+110-N-2*shaft)<1e-6
 print(stat)
write('BOM.csv',bom);write('readback.csv',summary)
(d/'meter.json').write_text(json.dumps(allstat,indent=2))
print(summary)
'''
(d/'audit.py').write_text(s)
s=(e/'screen.py').read_text().replace("R_E_","F_E_").replace("n='R_'","n='F_'").replace("'rollb-1','pitch') or 'bolt' in t or n=='F_E_base'","'rollb-1','pitch','pcap','rcap')").replace("mobile=t=='footplate' or 'bolt' in t or n=='F_E_base'","mobile=t in ('footplate','roll','rcap')").replace("if n.startswith('D_'):","if n.startswith('D_') or n in ('F_E_pin','F_E_collar'):").replace("n=='D_Collar'","n=='F_E_collar'").replace('t=="pitch"','t in ("pitch","pcap")').replace("len(data)==81","len(data)==77").replace('38*3240','38*2926')
s=s.replace("fits=[","fits=[{'F_E_pitch','F_E_portal'},").replace("   assert (norm(M-endpoint[t][0])<1e-7 or (t in (\"pitch\",\"pcap\") and norm(M[:,1]-endpoint[t][0][:,1])<1e-9))","   assert (norm(M-endpoint[t][0])<1e-7 or (t in ('pitch','pcap') and norm(M[:,1]-endpoint[t][0][:,1])<1e-9) or (t in ('roll','rcap') and norm(M[:,0]-endpoint[t][0][:,0])<1e-9))")
s=s.replace("if row['screen_mm']<=.2:warn.append(row)","if row['screen_mm']<=.2:warn.append(row)")
s=s.replace("stats={};result=[]","pairs=[];stats={};result=[]").replace("  if fam=='pitch_rod':","  pairs.append(row)\n  if fam=='pitch_rod':").replace("[('mesh_min',result)","[('pairs',pairs),('mesh_min',result)")
(d/'screen.py').write_text(s)
