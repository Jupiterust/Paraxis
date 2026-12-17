"""A 历史差量审计。只读 CSV / JSON / 源码，不导入工程模块。"""
from pathlib import Path
import hashlib, csv, json, io, sys
root=Path(sys.argv[1] if len(sys.argv)>1 else 'E:/Paraxis')
out=Path(__file__).resolve().parent
sources={}
def read(p):
    b=(root/p).read_bytes()
    sources[p]=[p,len(b),hashlib.sha256(b).hexdigest()]
    return b.decode('utf-8-sig')
def rows(p):return list(csv.DictReader(io.StringIO(read(p))))
def write(p,cols,vals):
    with (out/(p+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f); w.writerow(cols.split()); w.writerows(vals)
def l(i,n='budget.csv'):return rows(f'M4LR{i}_2026121{6 if i<=6 else 7}/'+n)
def eq(x,y):assert abs(x-y)<1e-6,(x,y)
def s(a,k):return sum(float(x[k]) for x in a)
m3=rows('M3_M4_Engineering_20261214/review_v1/data/M3_groups.csv')
m={t['group']:float(t['math_g']) for t in m3}
eq(sum(m.values()),15000)
g={t['group']:float(t['grams'])for t in rows('M4L_20261216/mass/groups.csv')}
eq(g['drive_proxy'],m['leg_drive'])
old=sum(g[x] for x in ('old_plate','old_shell','old_flange'))
new=sum(g[x] for x in ('backplate','shell','front','ties','adapter','new_flange'))
ext=g['frame_head']+g['output_head']
arms=g['arms']+g['hinges']
room=m['body']-new+old-ext-arms
a=l(6)[0]
frame=sum(float(a[x]) for x in ['frame','tray','hub_delta'])
eq(frame,float(a['net']))
trace=[]
def add(label,val,target,src):
    prev=trace[-1][2] if trace else 0
    eq(val,float(target))
    trace.append([label,val-prev,val,room-val-40,room-val-80,src])
add('L06M',frame,a['net'],'L6 stock.frame+tray+hub_delta')
for i,k in [(7,'L07A'),(8,'L08P')]:
    b=next(r for r in l(i) if list(r.values())[:2]==[k,'stock'])
    add(k,trace[-1][2]+s(l(i,k+'_E0.csv'),'change_g'),b['net'],k+'_E0.csv/change_g')
def arm(i,k):return s([t for t in l(i,k+'_E0.csv') if t['id'] in ('LAC2','RAC2')],'V')
r5=(arm(10,'L10R')-arm(8,'L08P'))*.0027
add('L08P+R5',trace[-1][2]+r5,l(11)[1]['net'],'L10R-L08P C2 x2')
for i,k in [(12,'L12S+G'),(13,'L13C'),(14,'L14C'),(15,'L15D'),(16,'L16T'),(17,'L17W')]:
    t=next(x for x in l(i) if list(x.values())[0]==k)
    val=float(t['net'])
    if i==17:eq(val,trace[-1][2]+s([r for r in l(17,'mass.csv') if r['tag']=='W'],'dm'))
    eq(room-val-40,float(t['m220']))
    add(k,val,t['net'],f'L{i} budget.csv net 与余量核对')
c=l(18,'J18C_fitted.csv')
dm=(s(c,'V')-s(l(17,'J17W_fitted.csv'),'V'))*.00785
clips=[r for r in c if r['id'].endswith('_clip')]
assert len(clips)==4
dm+=4*.30-s(clips,'V')*.00785
b=l(18)[0];eq(dm,float(b['vsW']))
add('L18C',trace[-1][2]+dm,room+float(b['integrated220'])-40,'J18C_fitted-J17W_fitted 四圈改计')
eq(dm-float(l(17)[2]['m220']),float(b['m220']))
write('upper_trace','model delta_g net_g remain220_g remain230_g basis',trace)
upper=m['leg_drive']-old+new+ext+arms+trace[-1][2]
base=upper+sum(m[t]for t in m if t not in ['leg_drive','body','drive'])
eq(base+880-15000,float(b['integrated220']))
oc=2*.52*(381.295425+150)
pe=rows('M4I2_20261216/BOM.csv')
cp=rows('M4H3_CP_20261216/BOM.csv')
sol=rows('M4I2R6_20261216/solids.csv')
dp=rows('M4J2R3_20261216/dp.csv')
dog=next(x for x in rows('M4K2_20261216/dogs/cad.csv') if x['D']=='18' and x['B']=='8')
f=json.loads(read('M4F3_20261215/S/mass.json'))['F3S']
assert pe[97]['role']=='portal' and pe[1]['role']=='P_boss'
full=[]
def put(k,x,qty,note,basis):
    full.append((k,qty,x,None if x is None else qty*x,None if x is None else qty*x,note,basis))
put('residual',m['leg_drive']-old,1,'八台旧机扣旧板壳法兰，待复称','groups.csv')
put('new',new,1,'新机替换件含搭片','groups.csv')
put('heads',ext,1,'外露紧固代理','groups.csv')
put('arms_hinges',arms,1,'初始臂铰，与下一行合读','groups.csv')
put('frame_joint_delta',trace[-1][2],1,'L18C 骨架托架及臂铰净增量','upper_trace.csv')
put('battery',m['battery'],1,'目标，未计入托架','M3_groups.csv')
put('OC_OD',g['OC_OD'],1,'仅替换原占位，J3 后续差额已入上账','groups.csv')
upd={t['name']:float(t['new_g']) for t in rows('M4J2R3_20261216/updates_c.csv')}
pilot=next(float(t['grams']) for t in rows('M4K_20261216/weight.csv') if t['name']=='C_pilot')
put('C_pilot',pilot,2,'OC 插芯','M4K weight.csv')
read('M4J_20261216/REPORT.md')
read('M4G_20261215/data/mass.csv')
for i,x in enumerate(pe[:106]):
    if x['role']=='P_fork':continue
    if x['role'] in upd:
        put('DP04update.'+x['role'],upd[x['role']],2,'替换旧件','updates_c.csv')
        continue
    if i in [1,28,29,30,33,34,97,43,74,22] or x['role']=='W0_rotor':continue
    put('PE02.'+x['role'],float(x['g']),2,x['basis'],f'M4I2 BOM.csv index {i}')
assert pe[22]['role']=='W0_rotor'
for x in sol:
    if x['trial_mass_g']:put('PE07.'+x['name'],float(x['trial_mass_g']),2,'材料试算','solids.csv')
put('J6006',335,2,'含电驱，替代 Drive 与 J6006','M4I2R6 REPORT.md')
tyre=next(float(x['volume_mm3'])/1000 for x in sol if x['name']=='Tyre')
put('tyre',None,2,f'单胎 Ø24 十二孔 {tyre:.9f} cm³ 乘密度','solids.csv')
put('W0_rotor',None,2,'不采用默认材质','CP09')
for t in dp[:13]:put('DP04.'+t['name'],float(t['g']),2,'仅13体，P四件由CP09承接','dp.csv')
put('DP05_delta',float(dog['extra_g']),2,'D18 B8 双叉与管合计净增量','dogs/cad.csv')
for q in ['case_left','case_right']:
    w=next(float(t['g']) for t in pe if t['role']==q)
    put('N16.'+q+'.remainder',220-w,2,'含轴，扣掉单列新壳件。拉紧件在驱动外','M4G data/mass.csv 与 CP09')
    full[-1]=(*full[-1][:4],full[-1][3]+20,*full[-1][5:])
reserve=4*(f['rod']-f['core']-f['U']-f['V'])
put('unknown',None,1,'主控线束、足踝未建件、紧固差额、胶及实测偏差等','需实物清单')
assert len(set(r[0] for r in full))==len(full)
write('ledger','group qty unit220_g total220_g total230_g boundary source',full)
for p in ['M4LR19_20261217/REPORT.md','M4LR18_20261217/REPORT.md','F0F1_S_01/mass.py','M4I2R6_20261216/REPORT.md','M4H3_CP_20261216/REPORT.md','M4F3_20261215/S/audit.py','M4K2_20261216/dogs/REPORT.md','M4L_20261216/mass/REPORT.md']:read(p)
write('sources','relative_path bytes sha256',sources.values())
known=sum(r[3]for r in full if r[3]!=None)
print('upper',upper,'base',base+880,'OC',oc,'known',known,'tire',2*tyre,'dp',s(dp[:13],'g')+float(dog['extra_g']),'CP',s(dp[13:],'g'))
print('conditional',known,known+40,'lower',known-upper-g['OC_OD']-650,'optional reserve',reserve)
write('cases','drive_g L18A_g upper_battery_OCOD_g lower_g partial_g tyres_cm3 extra_reserve_optional_g unknown_g',[[x,base+4*x,upper+g['OC_OD']+650,known-upper-g['OC_OD']-650+4*(x-220),known+4*(x-220),2*tyre,reserve,None]for x in (220,230)])
def current(name):
    with (out.parent/name).open(encoding='utf-8-sig')as fp:
        return list(csv.DictReader(fp))
if (out.parent/'lower/drive.csv').exists() and (out.parent/'upper/extra.csv').exists():
    top=current('upper/bom.csv')+current('upper/extra.csv')
    low=current('lower/bom.csv')
    drives=current('lower/drive.csv')
    all_ids=[t['id'] for t in top+low+drives]
    assert len(all_ids)==len(set(all_ids))
    check=[]
    for x in (220,230):
        a=sum(float(t['grams'])for t in top if t['grams'])
        b=sum(float(t['grams'])for t in low if t['grams'])+s(drives,'net'+str(x))
        eq(a,upper+650+g['OC_OD'])
        eq(a+b,known+4*(x-220))
        check.append([x,a,b,a+b,a+b-known-4*(x-220),len(all_ids)])
    write('audit','drive_g upper_g lower_g sum_g residual_g unique_ids',check)
