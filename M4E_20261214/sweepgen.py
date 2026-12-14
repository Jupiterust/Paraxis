from pathlib import Path
d=Path(__file__).parent
s=(d.parent/'M4D_20261214/mesh.py').read_text('utf8')
s=s[:s.index('def skip(')]
s=s.replace("('F0_'+side", "('r_F0_'+side").replace("  if cad.name=='CAD_215942':n={'AA2_pitch_pin':'B_short_pitch','AA2_upstream_seat':'B_short_seat'}.get(n,n)","  if n.startswith('E_'):n='R_'+n")
s=s.replace("if t in ('footplate','sole_pedestal','carrier','Roll_bearing_positive','Roll_axis','yaw_key'):","if t in ('footplate','carrier','roll','rollb1','rollb-1','pitch') or 'bolt' in t or n=='R_E_base':").replace("mobile=t in ('footplate','sole_pedestal')","mobile=t=='footplate' or 'bolt' in t or n=='R_E_base'")
s=s.replace("  pts=vert@M.T+P",'''  if n in ('R_E_shaft','R_E_crank','R_E_lock','R_E_retain','R_E_washer'):
   j=int(t[1])-1;c=g['channels'][j];U,O=map(np.array,[c['U'],c['O']])
   group='crank'+str(j);sg=(1 if side=='L' else -1)*(1-2*j)
   M=frame(O-U,sg*Y);P=U if n=='R_E_crank' else O
   move=2*sin(asin((c['Urad']+1e-6)/norm(U-O))/2)*np.max(norm(vert@M.T+P-O,axis=1))
  if k.startswith(('F0','S1')):
   assert norm(M-endpoint[t][0])<1e-7 and norm(P-endpoint[t][1])<1e-6,(t,k,P,endpoint[t][1])
  pts=vert@M.T+P''')
s+=r'''
fits=[{'R_E_pitch','R_E_flange'},{'R_E_roll','R_E_rollb'},{'R_E_shaft','R_E_support'},{'R_E_shaft','R_E_case'},{'D_Ball','D_Race'}]
def family(a,b):
 if 'R_E_portal' in (a,b) or 'R_E_pitch' in (a,b):
  return 'pitch_rod' if any(v in (a,b) for v in ('D_Tube','D_Bond','D_Seat')) else 'pitch'
 if 'R_E_footplate' in (a,b):return 'plate'
 if a.startswith('D_') and b.startswith('D_'):return 'link'
 if any(x in (a,b) for x in ('R_E_case','R_E_support','R_E_shaft','R_E_lock','R_E_washer','R_E_retain')):return 'output'
 return 'other'
stats={};result=[];warn=[];focused=[]
for k in geom:
 if not k.startswith(('leaf_','F0','S1')):continue
 endpoint={}
 if not k.startswith('leaf_'):
  for r in (d/('r_'+k+'.tsv')).read_text().splitlines():
   a,b,*q=r.split('\t');q=np.array(q,float);endpoint[b]=(q[:9].reshape(3,3).T,q[9:12]*1000)
 data=list(layout(k));assert len(data)==81
 best={}
 for (t,n,g,x,a,b,m),(u,o,h,y,c,f,j) in itertools.combinations(data,2):
  fam=family(n,o)
  movement=x+y+1e-5
  lower=norm(np.maximum(np.maximum(a-f,c-b),0))
  if g==h:reason='rigid'
  elif {n,o} in fits and (not t.startswith('N') or t[:2]==u[:2] and (n!='D_Ball' and o!='D_Ball' or t[:4]==u[:4])):reason='fit'
  elif lower-movement>4 and fam!='pitch_rod':reason='aabb'
  else:reason='fcl'
  stats[reason]=stats.get(reason,0)+1
  if reason!='fcl':continue
  dist=fcl.distance(m,j,fcl.DistanceRequest(),fcl.DistanceResult())
  assert np.isfinite(dist)
  row=dict(case=k,family=fam,A=t,B=u,mesh_mm=max(0,dist),motion_mm=movement,screen_mm=max(0,dist)-movement)
  if fam=='pitch_rod':focused.append(row)
  if fam not in best or best[fam]['screen_mm']>row['screen_mm']:best[fam]=row
  if row['screen_mm']<=.2:warn.append(row)
 result.extend(best.values())
for name,rows in [('mesh_min',result),('mesh_review',warn),('focus',focused)]:
 with (cad/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(result[0]));w.writeheader();w.writerows(rows)
(cad/'mesh_count.json').write_text(json.dumps(stats,indent=2))
assert sum(stats.values())==38*3240
print(stats,len(warn))
for f in sorted(set(r['family'] for r in result)):
 print(min([r for r in result if r['family']==f],key=lambda r:r['screen_mm']))
print(sorted(set((r['A'],r['B']) for r in warn if r['screen_mm']<=0))[:40])
'''
(d/'screen.py').write_text(s,encoding='utf8')
