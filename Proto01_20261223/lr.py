from pathlib import Path
import hashlib,csv
if not __debug__:raise RuntimeError
def read(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig')))
def out(n,v):
 with open(n+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,v[0]);w.writeheader();w.writerows(v)
root=Path('E:/Paraxis_N16_LR_20261222/08_handoff/LR35_v1')
T=root/'tables'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=root/'SHA256.txt'
h0=sha(m)
items=[]
for t in m.read_text(encoding='utf-8-sig').splitlines():
 h,n=t.split('  ',1)
 p=root/n
 assert p.resolve().is_relative_to(root.resolve()) and sha(p)==h,n
 items.append(dict(relative='LR35_v1/'+n,original=str(p),sha256=h,bytes=p.stat().st_size,origin='LR35'))
assert len(set(x['relative']for x in items))==len(items)==430 and sha(m)==h0
items.append(dict(relative='LR35_v1/SHA256.txt',original=str(m),sha256=h0,bytes=m.stat().st_size,origin='LR35'))
out('lr_sources',items)
s={r['code']:r for r in read('control.csv')}
a=read(T/'joint28_35.csv')
assert len(a)==len({x['code']for x in a})==110
for x in a:
 r=s[x['code']]
 assert x['source']=='T48' and x['over']==r['over_track_ticks'] and x['ankle_request_bad']==r['ankle_req_bad'] and x['release']=='0'
y=read(T/'joined35.csv')
assert len(y)==len({x['key']for x in y})==144
for x in y:
 assert x['release']==x['apply']==x['measured']=='0'
 assert abs(float(x['kg'])-float(x['kgBaseline'])-.002*float(x['extraFoot_g']))<1e-8
d=read(T/'merge35.csv')
assert len(d)==72
z=[]
for x in y:
 if x['mod']!='WD3' or x['assumption']!='A' or (x['model'],x['tier']) not in [('C18L','L7'),('C15L','L7-3')]:continue
 prev=next(i for i in y if i['key']==x['key'].replace('_WD3_','_WV_'))
 change=float(x['foot_g'])-float(prev['foot_g'])
 assert abs(change-.500779)<1e-6 and abs(float(x['kg'])-float(prev['kg'])-.002*change)<1e-9
 q=[i for i in d if i['key']==x['key']]
 assert len(q)==2 and {i['side']for i in q}=={'L','R'}
 for k in 'incrementKg kg d_m_x d_m_y d_m_z Jcg_xx Jcg_xy Jcg_xz Jcg_yy Jcg_yz Jcg_zz'.split():
  assert abs(float(q[0][k])-(-1 if k in ['d_m_z','Jcg_xz','Jcg_yz'] else 1)*float(q[1][k]))<1e-10
 z.append({**x,'D3_foot_g':change,'paired_T48_record_kg':next(v['mass_kg']for v in s.values()if v['plan']==x['plan'])})
assert len(z)==4
out('package35',z)
c=[x for x in read(T/'coverage35.csv') if float(x['filmU'])==32 and x['order']=='1' and x['tier'] in ['L7','L7-3'] and x['tag']=='WD3']
assert len(c)==10
out('heat35',c)
print('LR35 checked',len(items)-1,h0,'144 mass entries, 110 T48 only, 4 paired mass rows')
for i in c:print(i['tier'],i['coverage'],i['creep'])
ext=[x for x in read('external.csv') if x['origin']!='LR35']
out('external',ext+items)

