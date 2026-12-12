from pathlib import Path
import numpy as np,math,json,csv
from collections import Counter
w=Path.cwd(); rr=lambda n:json.loads((w/n).read_text('utf-8-sig'));meta=rr('../A_E0原生刚体注册与双侧接口.json');ff=rr('B_原生面读回.json'); af=rr('B_主动连杆和辅助轮面读回.json');ff.update(af)
src=rr('../A_数学Agent_11配置独立源核验与注册锚点.json')['records'][0]
actual={};rows=[];hip=json.loads(Path(meta['hip_source']).read_text('utf-8-sig'));Q=np.array(hip['math_to_cad'] if isinstance(hip['math_to_cad'],list) else [[0,-1,0],[.832782966460542,0,.5535996123311323],[-.5535996123311323,0,.832782966460542]])
def unit(v):return np.array(v)/np.linalg.norm(v)
def angle(v,k):return np.degrees(np.arctan2(np.linalg.norm(np.cross(unit(v),unit(k))),np.dot(unit(v),unit(k))))
def put(side,id,target,measurement,unit0,tol,method,source,unc=1e-6):
 e=float(np.linalg.norm(np.asarray(measurement)-np.asarray(target)))
 rows.append(dict(side=side,item=id,source=source,target=np.asarray(target).tolist(),actual=np.asarray(measurement).tolist(),error=e,error_allowance=unc,unit=unit0,tolerance=tol,status='通过' if e+unc<=tol else '需核对',method=method))
def faces(k,kind):return [(i,x) for i,x in enumerate(ff[k]['faces']) if x['kind']==kind]
def tube(k,want=None):
 cy=faces(k,'cylinder')
 ii,cf=max(cy,key=lambda f:f[1]['radius_mm']) if want is None else min(cy,key=lambda f:abs(f[1]['radius_mm']-want))
 a=unit(cf['axis']);p=np.array(cf['p_mm']); pl=[(np.dot(np.array(x['p_mm'])-p,a),i) for i,x in faces(k,'plane') if abs(np.dot(a,x['axis']))>0.9999999]
 z=[float(x[0]) for x in pl]
 if not z:raise ValueError(k)
 e1=p+min(z)*a;e2=p+max(z)*a
 return (e1+e2)/2,a,[e1,e2],cf['radius_mm'],k+'.cyl['+str(ii)+'] planes '+str([v[1] for v in pl])
def pa(k):
 pl=faces(k,'plane')
 return min(p[1]['p_mm'][2] for p in pl if abs(p[1]['axis'][2])>.999999)
for side,s in meta['E0'].items():
 pref=side+'.';g={k:np.array(v) for k,v in s['geometry'].items()};o=[];F=[]
 # Native CPE axis and base normal re-read using primary long straight cylinder and origin transform.
 cpe_key=pref+'CPE'; tip=np.array(ff[cpe_key]['transform_API'][9:12])*1000
 cz=unit(g['E']-g['C']);cs=[(i,v) for i,v in faces(cpe_key,'cylinder') if abs(v['radius_mm']-6)<1e-5 and abs(np.dot(v['axis'],cz))>.999999]
 ci,cf=min(cs,key=lambda x:np.linalg.norm(np.cross(np.array(x[1]['p_mm'])-tip,cz)))
 cz=unit(cf['axis'])*np.sign(np.dot(cf['axis'],cz))
 for i,(lo,hi) in enumerate(((224.,228.),(230.,234.)),1):
  k=pref+'clamp'+str(i); cc,ax,ends,rad,ref=tube(k,want=6)
  edge=sorted((p-tip)@cz for p in ends);F.append(cc);put(side,k+'.band_z',[lo,hi],edge,'mm',.02,'夹具圆柱中心线与两端平面相交，对实际CPE轴投影',ref)
  put(side,k+'.coaxial',0,np.linalg.norm(np.cross(cc-np.array(cf['p_mm']),cz)),'mm',.02,'夹具内圆距CPE外圆中心线',ref+' CPE face '+str(ci))
 put(side,'两夹持段中心 F',g['F'],np.mean(F,axis=0),'mm',.05,'两个圆环实测中心的均值',pref+'clamp1,2')
 for i in range(2):
  k=pref+'N'+str(i+1)+'_'
  U,_,_,_,ur=tube(k+'Ueye');V,_,_,_,vr=tube(k+'Veye')
  cs,ax,_,_,sr=tube(k+'shaft');case,_,_,_,_=tube(k+'case');Oc=cs+ax*np.dot(U-cs,ax); ax=ax*np.sign(np.dot(Oc-case,ax));o.append(Oc)
  for name,m,tgt,ref in [('U',U,g['U'][i],ur),('V',V,g['V'][i],vr),('O',Oc,g['O'][i],sr)]:
   put(side,k+name,tgt,m,'mm',.05,'圆孔轴与两端面的中面交点，轴心O用曲柄眼中面定位',ref)
  put(side,k+'outward_axis',0,angle(ax,s['output_axes_world'][i]),'°',.02,'轴线由壳体内侧至曲柄外侧定向',sr)
  put(side,k+'rod.eye.distance',np.linalg.norm(g['U'][i]-g['V'][i]),np.linalg.norm(U-V),'mm',.02,'两圈轴与两侧端面确定眼心',ur+'; '+vr)
  put(side,k+'crank.radius',24,np.linalg.norm(U-Oc),'mm',.02,'曲柄销眼心相对输出轴中心',ur+'; '+sr)
  v=unit(U-Oc);u=-cz;awm=np.array([0,1.,0]); gamma=np.degrees(np.arctan2(v@np.cross(awm,u),v@u));put(side,k+'gamma0',135,gamma,'°',.02,'对CPE轴与轮轴构成的归档初相平面读取有向角',ur+'; '+sr+'; CPE face '+str(ci)); sign=[1,-1] if side=='L' else [-1,1]
  name=side+'_N16_'+str(i+1);put(side,name,src['angles_deg'][name],sign[i]*(gamma-135),'°',.02,'归档135°基准到曲柄眼有向角，转换到物理外向轴',ur+'; '+sr)
  wmc,wm_ax,*_=tube(pref+'wheel');put(side,k+'parallel_to_WM',0,min(angle(wm_ax,ax),angle(-wm_ax,ax)),'°',.02,'轴线平行性，物理外向另验',sr+'; '+pref+'wheel')
 put(side,'输出中心距',120,np.linalg.norm(o[1]-o[0]),'mm',.02,'两输出轴站位由对应眼心中面定位',pref+'N1/2')
 put(side,'输出站位法向偏置',24,np.linalg.norm(np.mean(o,axis=0)-np.mean(F,axis=0)),'mm',.02,'输出中心中点至夹持带中心',pref+'clamps / shafts')
 rol=tube(pref+'Roll_axis');pit=tube(pref+'Pitch_axis');put(side,'Pitch→Roll有向高度',14,rol[0][2]-pit[0][2],'mm',.02,'两实际销轴中心在世界Z的有向差',rol[-1]+'; '+pit[-1])
 put(side,'Pitch与Roll正交',90,angle(rol[1],pit[1]),'°',.02,'两销圆柱轴',rol[-1]+'; '+pit[-1])
 put(side,'足底E0水平贴地',0,pa(pref+'footplate'),'mm',.02,'实际平面足板下表面',pref+'footplate')
 for k in ['wheel','aux_wheel']:
  c,ax,_,rad,ref=tube(pref+k);t=next(x for x in s['W0'] if x['wheel'].startswith('WM' if k=='wheel' else 'WA'))['E0']
  put(side,k+'.center',np.array(t['center'])*1000,c,'mm',.05,'同半径外圆两端界面中心；辅轮分带左右端分别取极值',ref)
  put(side,k+'.gap',t['contact_gap_m']*1000,c[2]-rad*np.sqrt(1-ax[2]**2),'mm',.02,'水平轮轴实际胎环外半径与轮心高度',ref)
 for group in (1,2):
  for j,role in [(2,'L1'),(4,'L4')]:
   k=pref+('G2_' if group==2 else '')+role;ref=next(x for x in hip['joints'] if x['id']==f'{side}.G{group}.J{j}'); v=unit(ref['unit_axis']); ar=[]
   for fi,f in faces(k,'cylinder'):
    d=Q@unit(f['axis'])
    if abs(abs(d[0])-abs(v[0]))>1e-5:continue
    d*=np.sign(d[0]*v[0]);p=v[1:];q=d[1:];val=np.degrees(np.arctan2(p[0]*q[1]-p[1]*q[0],p@q));ar.append((fi,val))
   name=f'{side}_M{(group-1)*2+(1 if j==2 else 2)}'
   if ar and max(i[1] for i in ar)-min(i[1] for i in ar)<.001:put(side,name,src['angles_deg'][name],float(np.mean([i[1] for i in ar])),'°',.02,'按圆柱倾角辨识相邻J2/J4轴，由CAD原参考射线恢复绕共同X的角度',k+' face '+str([i[0] for i in ar]))
   else:rows.append(dict(side=side,item=name,status='未决',method='原件相邻柱面未唯一识别',available=ar))
(w/'B_实体特征测量.json').write_text(json.dumps(rows,ensure_ascii=False,indent=1),'utf8')
print(Counter(r['status'] for r in rows));print([(r['side'],r['item'],r.get('error')) for r in rows if r['status']!='通过'])