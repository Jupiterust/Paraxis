from end15 import *
from itertools import product
pre={}
def evaluate(c,F,P0,Et,settle,phase,lead=0,edge=0,n=48,nr=6,nt=144,record=None):
    k=c['key'];par=dict(key=k,Et=Et,P0=P0,phase=phase,lead=lead,edge=edge,n=n,nr=nr,nt=nt)
    ident=(k[0],P0,Et,lead,edge,n,nr,nt)
    if ident not in pre:
        init=calc(**par,F=0*F)
        pre[ident]=init['delta']
    delta=pre[ident]
    return {**c,**calc(**par,F=F,imposed=delta,settle=settle,record=record)}
items=list(cases())
ro=[]
for P,Et,h in product([2500,3000],[210000,110000,75000],[0,.002,.005]):
 for c,F in items:
    for angle in range(0,360,60):
        r=evaluate(c,F,P,Et,h,angle)
        ro.append(r)
 print(len(ro),P,Et,h,flush=True)
write('assembly',ro)
rd=[]
for P,Et,h in product([2500,3000],[210000,110000],[0,.005]):
 for c,F in items:
    if c['tag']!='RE' or c['key']!='LC':continue
    for angle,lead,edge in product(range(0,360,15),(0,2,-2),(0,1)):
        rd.append(evaluate(c,F,P,Et,h,angle,lead,edge))
write('lead',rd)
sm=[]
for P,Et,h in product([2500,3000],[210000,110000,75000],[0,.002,.005]):
 v=[r for r in ro if r['P0']==P and r['Et']==Et and r['settle']==h]
 assert len(v)==144
 def issue(k):return len(set((r['key'],r['tag'])for r in v if r[k]<0))
 w=max(v,key=lambda t:t['peak'])
 sm.append(dict(P0=P,Et=Et,h=h,rootLift=issue('rootSign_um'),capLift=issue('capSign_um'),minCap=min(q['capSign_um']for q in v),peakKey=w['key'],peakCase=w['tag'],peakPhase=w['phase'],**{k:max(q[k] for q in v) for k in ['peak','line','neck','first','tube_abs','phi','res']}))
write('envelope',sm)
out=[]
for i,(E0,h,lead) in enumerate(product([210000,110000],[.005],[0,2,-2])):
 v=max([a for a in rd if a['P0']==2500 and a['Et']==E0 and a['settle']==h and a['lead']==lead and a['edge']==0],key=lambda a:a['peak'])
 c,F=next((c,F)for c,F in items if c['tag']==v['tag'] and c['key']==v['key'])
 for n,nr,nt in [(48,6,144),(96,8,288),(192,12,576)]:
    out.append(evaluate(c,F,2500,E0,h,v['phase'],lead,0,n,nr,nt,record=f'helix_{i}'if n==48 else None))
write('helixGrid',out)
write('pre',[dict(zip(['side','P0','Et','lead','edge','n','nr','nt','delta'],[*u,v])) for u,v in pre.items()])
print('done',len(pre))

