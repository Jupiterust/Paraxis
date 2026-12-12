import csv,json,math,sys
from pathlib import Path
import numpy as np
from collections import Counter
w=Path.cwd();B=w.parent/'B_共同E0'; load=lambda f:json.loads(Path(f).read_text('utf-8-sig'))
C=w.parent/'C_十配置'; M=load(C/'C_逐配置数学回测目标.json'); bp=load(B/'B_同版定姿与原生引用终检.json')['components']; d0=load(w.parent/'A_E0原生刚体注册与双侧接口.json')
hip=load(Path(d0['hip_source'])); orbit=hip['math_to_cad']
reg=np.array([[0,-1,0],[.832782966460542,0,.5535996123311323],[-.5535996123311323,0,.832782966460542]]) if isinstance(orbit,dict) else np.array(orbit)
ff=load(B/'B_原生面读回.json');ff.update(load(B/'B_主动连杆和辅助轮面读回.json'));ff.update(load(B/'B_第二轮架杆原生数据.json')['faces'])
tsv={}
for row in csv.reader((C/'C_构造位姿.tsv').open(encoding='utf-8-sig'),delimiter='\t'):
 if len(row)==18:tsv.setdefault(row[0],{})[row[1]]=np.array(row[2:],float)
tsv['E0']={k:np.array(v['tf'],float) for k,v in bp.items()}
unit=lambda v:np.array(v)/np.linalg.norm(v)
vecangle=lambda a,b:math.degrees(math.atan2(np.linalg.norm(np.cross(unit(a),unit(b))),np.dot(unit(a),unit(b))))
rotangle=lambda a:math.degrees(math.atan2(np.linalg.norm([a[2,1]-a[1,2],a[0,2]-a[2,0],a[1,0]-a[0,1]])*.5,(np.trace(a)-1)*.5))
def feature_at(k,t):
 h=np.array(bp[k]['tf']);e=h[:9].reshape(3,3);R=t[:9].reshape(3,3); r=e.T@R;out=[]
 for i,v in enumerate(ff[k]['faces']):
  p=(np.array(v['p_mm'])-h[9:12]*1000)@r+t[9:12]*1000; out.append((i,v['kind'],v['radius_mm'],p,np.array(v['axis'])@r))
 return out
def tube(ft,want=None):
 cs=[v for v in ft if v[1]=='cylinder']; c=max(cs,key=lambda v:v[2]) if want is None else min(cs,key=lambda v:abs(v[2]-want))
 i,_,r,p,a=c;a=unit(a)
 pls=[(np.dot(v[3]-p,a),v[0]) for v in ft if v[1]=='plane' and abs(np.dot(a,v[4]))>.9999999]
 zs=[v[0] for v in pls];ends=[p+z*a for z in (min(zs),max(zs))]
 return (ends[0]+ends[1])/2,a,ends,r,f'cyl {i} / planes {[v[1] for v in pls]}'
def validate(cfg):
 file=w/('D_逐实例实测_'+cfg+'.json');extfile=w/('D_足轮材料最低点_'+cfg+'.json');pf=w/('D_白名单_'+cfg+'.json')
 if not all(p.exists() for p in [file,extfile,pf]):return
 rows=[]; pose=load(file);ext=load(extfile);target=M[cfg]; pair=load(pf); roles=tsv[cfg]
 def put(role,label,value,goal,tol,units,ref,e=1e-6,typ=''):
  goal=np.array(goal,dtype=float);val=np.array(value,dtype=float);err=float(np.linalg.norm(val-goal));status='通过' if err+e<=tol else '超差'
  rows.append(dict(key=cfg,role=role,item=label,actual=val.tolist(),target=goal.tolist(),error=err,reserve=e,tolerance=tol,unit=units,method=ref,status=status,type=typ))
 def unknown(role,label,detail):rows.append(dict(key=cfg,role=role,item=label,status='未决',method=detail))
 tt={k:np.array(v['T']) for k,v in pose.items()}
 for k,t in tt.items():
  tgt=roles[k]; put(k,'实例原点',1000*t[9:12],1000*tgt[9:12],.05,'mm','SolidWorks 主装配指定配置的 GetTotalTransform 与冻结实例注册链')
  A=t[:9].reshape(3,3); R=tgt[:9].reshape(3,3); put(k,'实例旋转',rotangle(A.T@R),0,.02,'deg','实际实例三轴的相对旋转')
 dr=target['body_matrix_math'];body=np.array(dr)[:3,:3]; ht=tt['Body.hip_reference']; be=np.array(bp['Body.hip_reference']['tf']); observed_body=ht[:9].reshape(3,3).T@be[:9].reshape(3,3);put('Body.hip_reference','机身刚体朝向',rotangle(observed_body.T@body),0,.02,'deg','真实髋参考轴实例零位回读')
 for sk,st in target['sides'].items():
  K=sk+'.'; ev=d0['E0'][sk]; f={short:feature_at(K+short,tt[K+short]) for short in ['CPE','wheel','aux_wheel','Pitch_axis','Roll_axis','footplate','clamp1','clamp2']}
  def feat(r):return feature_at(K+r,tt[K+r])
  cpe=tt[K+'CPE'];c0=cpe[9:12]*1000;cax=cpe[:9].reshape(3,3)[2];cz=unit(cax)
  for role,tgt in [('C','C_mm'),('P','P_mm'),('DP','D_mm')]:
   put(K+role,'原生铰心' if role!='DP' else '原生D端定位基准',1000*tt[K+role][9:12],st[tgt],.05,'mm','同侧实体既有中心基准及本配置实际实例变换')
  cs=[t for t in f['CPE'] if t[1]=='cylinder' and abs(t[2]-6)<1e-5 and abs(t[4]@cz)>.9999999]
  ce=min(cs,key=lambda v:np.linalg.norm(np.cross(v[3]-c0,cz)));cz=unit(ce[4])*np.sign(ce[4]@cz); fs=[]
  for k,expected in [('clamp1',[224,228]),('clamp2',[230,234])]:
   cc,ax,ends,r,ref=tube(f[k],6);fs.append(cc);put(K+k,'安装带两边',sorted(float((v-c0)@cz) for v in ends),expected,.02,'mm',ref)
   put(K+k,'对Ø12宿主轴横向偏移',np.linalg.norm(np.cross(cc-ce[3],cz)),0,.02,'mm',ref)
  F=np.mean(fs,axis=0);put(K+'clamps','F',F,st['F_mm'],.05,'mm','两夹持环圆柱及端面所定的中点')
  sole=tt[K+'footplate'];Rs=sole[:9].reshape(3,3).T;put(K+'footplate','足板姿态',rotangle(Rs.T@np.array(st['sole_R'])),0,.02,'deg','同配置原生足板主轴')
  put(K+'footplate','足板原点',sole[9:12]*1000,st['sole_reference_mm'],.05,'mm','足板局部原点')
  low=min(v['xyz_mm'][2] for v in ext[K+'footplate']);put(K+'footplate','全板实际最低点',low,st['foot_gap_mm'],.02,'mm','真实足板体 GetExtremePoint 世界−Z')
  # Six measured planes of the native box provide its eight vertices. Screen the four material corners of the lower face.
  faces0=ff[K+'footplate']['faces'];pe=np.array(bp[K+'footplate']['tf']);ER=pe[:9].reshape(3,3); bs=[]
  for ai in range(3):
   vv=[(np.array(x['p_mm'])-1000*pe[9:12])@ER.T for x in faces0 if x['kind']=='plane' and abs((np.array(x['axis'])@ER.T)[ai])>.9999999]
   bs.append([min(v[ai] for v in vv),max(v[ai] for v in vv)])
  corners=np.array([[xx,yy,bs[2][0]] for xx in bs[0] for yy in bs[1]]); cn=corners@Rs.T+sole[9:12]*1000
  refcorner=corners@np.array(st['sole_R']).T+np.array(st['sole_reference_mm']);put(K+'footplate','四个下表面材料角点',np.max(np.linalg.norm(cn-refcorner,axis=1)),0,.05,'mm','六个实际平面交点及当前真实实例变换')
  oc=[]; pitch=tube(f['Pitch_axis']);roll=tube(f['Roll_axis']);expected_roll=np.array(st['roll_axis']);expected_pitch=np.array(st['pitch_axis'])
  for nr,rr,expected_v,point in [('Roll',roll,expected_roll,st['roll_center_mm']),('Pitch',pitch,expected_pitch,st['pitch_center_mm'])]:
   # Signed positive direction recovered with the physical archived pin's local +Z marker.
   tn=tt[K+nr+'_axis']; e0=np.array(bp[K+nr+'_axis']['tf'])
   h=np.array(ev['ankle_axes'][nr+'_axis']['axis']);axis_local=e0[:9].reshape(3,3)@h
   ax=unit(rr[1])*np.sign(unit(rr[1])@(tn[:9].reshape(3,3).T@axis_local))
   put(K+nr+'_axis','销轴有向角',vecangle(ax,expected_v),0,.02,'deg',rr[-1])
   put(K+nr+'_axis','销轴中心',rr[0],point,.05,'mm',rr[-1])
   put(K+nr+'_axis','轴线横向偏移',np.linalg.norm(np.cross(rr[0]-point,unit(expected_v))),0,.02,'mm',rr[-1])
  delt=np.array(st['roll_center_mm'])-np.array(st['pitch_center_mm'])
  put(K+'carrier','Pitch→Roll有向偏置',(roll[0]-pitch[0])@unit(delt),14,.02,'mm','两轴中面及冻结支承链局部方向')
  for i in range(2):
   pre='N'+str(i+1)+'_'; uc=tube(feat(pre+'Ueye'));vc=tube(feat(pre+'Veye'));sh=tube(feat(pre+'shaft'));case=tube(feat(pre+'case'));U=uc[0];V=vc[0];ca=sh[1];O=sh[0]+np.dot(U-sh[0],ca)*ca;ax=ca*np.sign((O-case[0])@ca);oc.append(O)
   for r,v in [('O',O),('U',U),('V',V)]:put(K+pre,r+'眼心或轴心',v,st[r+'12_mm'][i],.05,'mm',uc[-1]+' + '+vc[-1]+' + '+sh[-1])
   put(K+pre,'物理外向轴角',vecangle(ax,st['output_axes'][i]),0,.02,'deg',sh[-1]+' 与壳体中面定向')
   put(K+pre,'定长杆两眼距',np.linalg.norm(U-V),315.70643088023195,.02,'mm',uc[-1]+' / '+vc[-1])
   put(K+pre,'曲柄半径',np.linalg.norm(U-O),24,.02,'mm',sh[-1]+' / '+uc[-1])
   # Transport the part-resolved crank zero onto the current CPE and take the signed angle around the measured outward shaft.
   v=unit(U-O); ze=np.array(ev['geometry']['U'][i])-np.array(ev['geometry']['O'][i]);E0cp=np.array(bp[K+'CPE']['tf'])[:9].reshape(3,3); curr=cpe[:9].reshape(3,3)
   uz=unit(ze@E0cp.T@curr);v0=unit(uz-ax*np.dot(ax,uz));v1=unit(v-ax*np.dot(ax,v));ang=math.degrees(math.atan2(np.dot(ax,np.cross(v0,v1)),v0@v1))
   nm=sk+'_N16_'+str(i+1);put(K+pre,nm,ang,target['angles_deg'][nm],.02,'deg','由真实曲柄眼与固定在CPE上的零位方向恢复有向外向角',typ='active')
  put(K+'outputs','输出中心距',np.linalg.norm(oc[1]-oc[0]),120,.02,'mm','两实测轴站位的距离')
  put(K+'outputs','输出法向偏置',np.linalg.norm(np.mean(oc,axis=0)-F),24,.02,'mm','两实测轴中点到 F')
  for r in ['wheel','aux_wheel']:
   wc,wa,eds,rad,ref=tube(f[r]);t=st['wheels'][r]; tk=tt[K+r];e0=np.array(bp[K+r]['tf']);arch=next(v['E0']['axis'] for v in ev['W0'] if v['wheel'].startswith('WA' if r=='aux_wheel' else 'WM'))
   transported=unit(np.array(arch)@e0[:9].reshape(3,3).T@tk[:9].reshape(3,3));wa*=np.sign(wa@transported)
   put(K+r,'轮轴有向角',vecangle(wa,t['axis']),0,.02,'deg',ref)
   put(K+r,'轮心',wc,t['center_mm'],.05,'mm',ref)
   put(K+r,'实际胎面最低点',min(v['xyz_mm'][2] for v in ext[K+r]),t['min_gap_mm'],.02,'mm','真实轮体全体 GetExtremePoint 世界−Z')
   vertical=np.array([0.,0.,1.]);radial=-unit(vertical-wa*(wa@vertical))
   if r=='aux_wheel':stations=[-.012,-.020,.012,.020]; nominal_contacts=[wc+wa*zs*1000+radial*rad for zs in stations]
   else:
    zs=-14*float(np.sign(wa[2])) if abs(wa[2])>1e-12 else 0.;nominal_contacts=[wc+wa*zs+radial*rad]
   # Check actual material point identity against the nearest corresponding archived band position, including four WA contacts.
   goal=np.array(t['contact_points_mm']);nearest=[min(np.linalg.norm(g-p) for p in nominal_contacts) for g in goal]
   put(K+r,'胎面材料点至归档材料点最大差',max(nearest),0,.05,'mm','由胎冠半径、实际有向轮轴与胎面带宽定义')
   if cfg=='Q1_K012' and sk=='L' and r=='wheel':
    yaw=math.atan2(wa[0],-wa[1]);put(K+r,'Q₁ 主轮微小航向',yaw,target['heading_left_main_rad'],1e-6,'rad','带符号轮轴投影；区间须完全为负侧',e=2e-10);rows[-1]['negative_interval']=(yaw+2e-10<0)
  # Eight true motor angles from adjacent material cylinder axis and the transported motor baseline.
  for group in (1,2):
   for jnt,link in [(2,'L1'),(4,'L4')]:
    role=K+('G2_' if group==2 else '')+link; ref=next(x for x in hip['joints'] if x['id']==f'{sk}.G{group}.J{jnt}');r0=unit(ref['unit_axis']);ar=[]
    for fi,kind,_,_,normal in feature_at(role,tt[role]):
     if kind!='cylinder':continue
     v=reg@observed_body.T@normal
     if abs(abs(v[0])-abs(r0[0]))>1e-5:continue
     v*=np.sign(v[0]*r0[0]);p=r0[1:];q=v[1:];ar.append((fi,math.degrees(math.atan2(p[0]*q[1]-p[1]*q[0],p@q))))
    name=sk+'_M'+str((group-1)*2+(1 if jnt==2 else 2))
    if ar and np.ptp([v for _,v in ar])<.001:put(role,name,np.mean([v for _,v in ar]),target['angles_deg'][name],.02,'deg','原生相邻柱面 '+str([k for k,v in ar])+' 在实测机身基准内绕固定驱动轴的有向变化',typ='active')
    else:unknown(role,name,'被动侧柱面无法唯一归类')
 data={'config':cfg,'source':target['source_key'],'native_hashes':{'native_transforms':file.name,'native_extreme':extfile.name},'rows':rows,'pair_slot_count':len(pair),'physical_contact_role':target['contact'],'counts':dict(Counter(r['status'] for r in rows))}
 (w/('D_判定_'+cfg+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=1),'utf8')
 print(cfg,data['counts'],[(r['role'],r['item'],r.get('error')) for r in rows if r['status']!='通过'])
for cfg in (sys.argv[1:] or M.keys()):validate(cfg)