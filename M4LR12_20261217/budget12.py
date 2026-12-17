from joint12 import *
l=p.parent/'M4LR11_20261217'
base={t['name']:float(t['net']) for t in table(l/'budget')}
def vals(k):return {r['id']:float(r['V'])*.00785 for r in table(k)}
def mass(k):return sum(vals(k).values())
old=vals(p/'L10R_E0')
F=mass('frame/retain')-sum(old[k]for k in vals('frame/retain'))
deleted=sum(old[t['id']]for t in table(l/'nutRemoved'))
combo={}
for k,alt in [('M','R'),('S','T')]:
 g=vals('J12'+k);dj=sum(g.values())-deleted
 riv=mass('J12'+alt)-sum(x for i,x in g.items()if i.endswith(('_pull','_tab')))
 combo['L12'+k]=base['L10R']+F+dj
 combo['L12'+alt]=combo['L12'+k]+riv
 assert abs(mass('L12'+k+'_E0')-sum(old.values())-dj-F)<1e-5
 print(k,dj,F,riv)
# direct substitution for L08P with R5, unchanged frame
s=vals(p.parent/'M4LR8_20261217'/'L08P_E0')
k8=set(t for t in s if t[:2]in ['LC','LD','RC','RD'] and not t.endswith(('_beam','_rivet','_b2','_b3')))
print(sorted(k8))
assert len(k8)==20 or len(k8)==24
combo['L08P+R5+J12S']=base['L08P+R5']+mass('J12S')-sum(s[t]for t in k8)
combo['L12S+G']=combo['L12S']+mass('J12G')
combo['L08P+R5+J12G']=combo['L08P+R5+J12S']+mass('J12G')
out=[]
for name,m in {**{k:base[k]for k in ['L08P','L08P+R5','L10R_P']},**combo}.items():
 out.append(dict(name=name,net=m,vsL10RP=m-base['L10R_P'],vsWorking=m-base['L08P+R5'],**{f'm{i}':651.4067310517646-m-4*(i-210)for i in [210,220,230,250]}))
write('budget',out)

