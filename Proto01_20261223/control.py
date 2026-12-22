from pathlib import Path
import numpy as np, csv,hashlib,collections,ast,json
J=Path('E:/Paraxis/Joint28_20261223')
W=Path('F:/Paraxis_Work/Joint28_20261223')
H=[0,1,2,3,6,7,8,9]; axes='LM1 LM2 LM3 LM4 LN1 LN2 RM1 RM2 RM3 RM4 RN1 RN2'.split()
def rows(f):return list(csv.DictReader(f.open(encoding='utf-8-sig')))
def out(name,a):
 with open(name+'.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
D={Path(x['file']).name:x['sha256'] for x in rows(J/'power/results/inputs.csv')}
def keyed(t):return {r['code']:r for r in rows(J/t)}
K=keyed('comparisons.csv');R=keyed('recheck28.csv');T=keyed('power/results/audit.csv');S=keyed('thermal28.csv')
results=[];by=[];cases={}
for group in sorted((J/'base').glob('*28[PU].csv')):
 for row in rows(group):
  c=row['code'];p=row['plan'];r=K[c];t=T[c];k=R[c];s=S[c]
  def wave(suffix):
   f=c+suffix+'.npz';path=(J/f) if (J/f).exists() else W/f
   assert sha(path)==D[f],f
   return np.load(path,allow_pickle=False)
  with wave('')as w,wave('_ref') as v:
   a=w['d'].astype(float);tol=w['tol'];m=w['met'].astype(float);sy=v['sy'];F=w['F'].astype(float);f=w['f'].astype(float);y=w['y'].astype(float)
  assert a.shape[:2]==(4170,12) and len(sy)==12
  assert list(sy[:,3])==([27]*4+[210]*2)*2 if p=='U27' else list(sy[:,3])==[25,27,27,27,210,210,27,25,27,27,210,210]
  rpm=a[:,:,2];ax=rpm[:,H];i,j=np.unravel_index(ax.argmax(),ax.shape);j=H[j]
  assert abs(ax.max()-float(row['rpmH']))<.0001 and abs(349-rpm[:,3].max()-float(row['rpmMargin']))<.0001
  assert (ax.max()>349)==('shaft'in row['why'])
  er=a[:,:,7]/tol; over=(er.max(1)>1).sum()
  assert over==int(r['over'])==int(t['all_bad']) and int(row['strict'])==0
  hit=a[2993:3156,:,25].max()*1e6
  assert abs(hit-float(k['maxSingle']))<.0001 and int(t['req_only_bad'])==int(s['reviewed'])
  for l in range(12):
   by.append(dict(code=c,axis=axes[l],ratio=sy[l,3],screen_rpm=sy[l,10],peak_rpm=rpm[:,l].max(),tick=rpm[:,l].argmax(),over_speed_ticks=(rpm[:,l]>sy[l,10]).sum(),track_over_ticks=(er[:,l]>1).sum(),req_A=m[:,l,8].max(),torque_peak_Nm=a[:,l,10].max()))
  opt=ast.literal_eval(row['options']);cases[c]=opt
  side=int(y[2993:3156,1].sum()<0)
  ref=F[:-1]+(.5-.5/int(row['sub']))*np.diff(F,axis=0)
  Fy=ref[3050:3071,1,:]
  target=.5*(Fy[:,2]+(2*side-1)*(Fy[:,3]-.05*Fy[:,1])/.042)
  obs=f[3050:3071,4+side:8:2,2].sum(1)
  weak=np.maximum(0,target-obs).sum()/360
  early=a[3005:3032,8,25].max()*1e6
  late=a[3045:3076,8,25].max()*1e6
  rec=er[3032:3156].max()
  for field,value in [('weakR',weak),('early3',early),('late3',late),('rec',rec)]:
   assert abs(float(k[field])-value)<1e-4,(field,c,value,k[field])
  assert abs(float(r['rec'])-rec)<1e-4
  results.append(dict(code=c,plan=p,mass_kg=row['kg'],dv_mm_s=opt['g']*1000,sub=row['sub'],delay=row['delay'],lat=row['lat'],why=row['why'],hip_rpm=ax.max(),tick=i,peak_axis=axes[j],hip_margin_rpm=349-ax.max(),left_M4_only_margin_rpm=row['rpmMargin'],over_speed_ticks=(ax.max(1)>349).sum(),over_track_ticks=over,recovery=rec,max_uJ=hit,earlyRM3_uJ=early,lateRM3_uJ=late,weak_R_Ns=weak if opt['g'] else '',weak_R_N=obs.mean() if opt['g'] else '',reference_R_N=target.mean() if opt['g'] else '',hip_req_bad=s['reviewed'],hip_real_bad=s['real_reviewed'],ankle_req_bad=t['ankle_request_bad'],npz_sha256=D[c+'.npz'],ref_sha256=D[c+'_ref.npz']))
assert len(results)==len(cases)==110
out('control',results);out('axis_checks',by)
Path('profiles.json').write_text(json.dumps(cases,sort_keys=True,indent=1,allow_nan=False))
for p in ['Pair','U27']:
 g=[r for r in results if r['plan']==p]
 print(p,len(g),collections.Counter(z for r in g for z in r['why'].split('|')),collections.Counter(r['peak_axis']for r in g if r['hip_margin_rpm']<0),max(float(r['hip_rpm'])for r in g))
 print('ankle req,hip real,hip req',*[sum(int(r[k])>0 for r in g)for k in ['ankle_req_bad','hip_real_bad','hip_req_bad']])
