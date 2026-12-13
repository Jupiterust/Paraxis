from pathlib import Path
import hashlib,json,collections
root=Path(__file__).resolve().parent.parent
def j(p):return json.loads(p.read_bytes())
def jl(p):return [json.loads(x) for x in p.read_bytes().splitlines()]
def dig(b):return hashlib.sha256(b).hexdigest().upper()
def sha(p):return dig(p.read_bytes())
dirs=[root/('F0F1_resume%02d'%i) for i in range(1,6)]
out,_,_,p4,p5=dirs
K=p4/'run/K00';r5=p5/'run';N=j(r5/'nodes.json')
def review(folder):
 r=folder/'run';ls=jl(r/'journal.jsonl');prior='0'*64
 for i,(m,b0) in enumerate(zip(ls,(r/'journal.jsonl').read_bytes().splitlines(keepends=True)),1):
  assert m['seq']==i and m['previous']==prior and m['program_lock']==sha(folder/('entry05.json' if folder==p5 else 'entry04.json' if folder==p4 else 'lock.json')).lower()
  prior=dig(b0).lower()
  if m['event']=='sealed':
   for n,h0 in m['files'].items():assert sha(r/m['scope']/n).lower()==h0
  if m['event']=='native_return':assert sha(r/m['scope']/(m['ticket']+'.return.json')).lower()==m['h']
  if m['event']=='committed':assert sha(r/m['scope']/(m['file']+'.json')).lower()==m['sha']
  if m['event']=='tree_end':
   q=m['proof'];assert q==j(r/m['scope']/'exit.json')
   print(m['scope'],q['exit_proved'],[e['exit'] for e in q['exits']],(m['deadline']-q['confirmed_ns'])/1e9)
 print(folder.name,len(ls),prior,collections.Counter(x['event'] for x in ls))
 return ls

def trace(folder):
 ls=review(folder);r=folder/'run'
 for s in sorted(set(m['scope'] for m in ls)):
  stack=[];ids={};tickets=[];done=[]
  for x in (m for m in ls if m['scope']==s):
   ev=x['event']
   if ev=='reserve_child':
    assert x['outer']==(stack[-1] if stack else x['slot'])
    assert x['ix']==len(ids) and x['before']==(1 if folder==p5 and s=='K00' else 31)-len(ids) and x['after']==(0 if folder==p5 and s=='K00' else 30)-len(ids) and x['id'] not in ids
    ids[x['id']]=x
   if ev=='native_start':
    t=x['ticket'];assert t in ids and t not in tickets and ids[t]['h']==x['h']
    stack.append(t)
   if ev=='native_entered':
    t=x['ticket'];assert t==stack[-1] and t not in tickets and ids[t]['h']==x['h']
    tickets.append(t)
   if ev=='native_return':
    t=x['ticket'];assert t==stack.pop() and t in tickets and t not in done
    done.append(t)
   if ev=='sealed':assert not stack and len(done)==len(tickets)==len(ids)
  if ids:print(s,len(ids),len(tickets),len(done),stack)
 for meta in r.glob('*/*.array.json'):
  raw=(meta.parent/(meta.name[:-11]+'.bin')).read_bytes();a=j(meta)
  assert dig(raw).lower()==a['sha']
  for x in a['arrays']:
   b=x['offset'];assert dig(raw[b:b+x['bytes']]).lower()==x['sha']
 return ls

logs=[trace(di) for di in dirs]
assert not any(t['phase'] for l in logs[:3] for t in l)
rr=[t for l in logs[3:] for t in l if t['phase']==1]
assert [t['scope'] for t in rr if t['event']=='reserve_slot']==['K00','K08']+['K%02d'%i for i in range(1,8)]
assert sum(t['event']=='reserve_recertification' for t in rr)==1
counter=collections.Counter(t['kind'] for t in rr if t['event']=='reserve_child')
assert counter==dict(lower_closed=72,planar_inverse=72,proxy_from_points=72,analytic_state=9,n16_inverse=18,n16_proxy=18,assemble=9,bound=10)
assert sum(t['event']=='native_return' for t in rr)==279
assert [t['scope'] for t in rr if t['event']=='failure']==['K00']
assert all(t['ns']<t['deadline'] for t in rr)
old=logs[3][352]['h']
assert old==j(r5/'K00/prior_identity.json')['bound_argument_sha']
assert j(p4/'run/G0_release.json')['context']==sha(p4/'run/G0/context.json').lower()
assert len(N)==9
import math
def dot(u,v):return math.fsum(a*b for a,b in zip(u,v))
def norm(a):return max(abs(t) for row in a for t in row)
lines5=[];mx=[];tight=[];margin=[];allg=[];res=[]
for n,x in enumerate(N):
 assert x['k']==n and x['passed'] and not x['issues']
 f=r5/('K%02d'%n);b=j(f/'bounds.json');assert b==x['bounds']
 fraw=f if n else K
 W=j(fraw/'original.json');T=j(fraw/'derivatives.json')
 assert T==j(next(fraw.glob('*.30.return.json'))) and W['angles']==x['angle_deg'] and not W['passed']
 assert W['feet']==[[0.,-.125,.05],[.002*n,.125,(440-5*n)/8000]]
 assert W['steps'][-1]['closure']<=5e-5 and b['foot_lower_mm']==[0,5*(8-n)/8]
 assert all(abs(v-q)<1e-12 for v,q in zip(T['rates'],[dot(row,T['legs'][0]['du']+T['legs'][1]['du']) for row in T['G']]))
 for i,d in enumerate(T['legs']):
  m=b['protected'][i];allg.append(m)
  q=d['J'];v=d['du'];a=d['Y']
  assert d['factor']['factor_calls']==d['factor']['solve_calls']==1
  rr=max(abs(dot(r0,v)+y) for r0,y in zip(q,d['Hs']))
  inv=max(sum(abs(dot(u,c)-int(i0==j0)) for j0,c in enumerate(zip(*q))) for i0,u in enumerate(a))
  mx.append((rr,inv))
  assert rr<1e-12 and inv<1e-11
  assert 0<m['kappa']<1 and m['kJ']<1 and m['reference_m']['self_map_slack']>0
  assert m['rho_m']+m['kappa']*1e-5<1e-5
  for ix,edge in enumerate(m['yaw_roots']):
   mmx=max(map(abs,edge));rr0=m['yaw_drift']
   if ix==m['yaw_kept']:assert mmx+rr0<.75
   else:assert min(min(map(abs,edge)),2*math.pi-mmx)-rr0>.75 and edge[0]*edge[1]>0
  for x1,x2 in m['forward_box']['original']+m['velocity_residual']+m['forward_box']['dR']:assert x1<=0<=x2
  for (lo,hi),target in zip(m['forward_box']['dv'],[.016*i,0.,-.005*i]):assert lo<=target<=hi
  assert b['transmission'][i]['A_smin']>1e-11
  for jj,y in enumerate(b['transmission'][i]['cranks']):
   assert y['B'][0]*y['B'][1]>0 and y['physical_deg'][0]<=W['angles'][8+2*i+jj]<=y['physical_deg'][1]
  rawprox=W['N'][i]['space']
  assert rawprox['min_side_mm']>0 and not rawprox['axis_hits']
  margin.append(min(row['signed_sample_mm'] for row in rawprox['by_pair_axis'])-b['geometry'][i]['axis_guard_mm'])
 assert len(b['windows'])==8
 for jj,t in enumerate(b['windows']):
  assert t['raw']==W['angles'][jj] and t['deg'][0]<=t['raw']<=t['deg'][1]
  for key in ['49','51']:
   assert abs(int(key)-max(map(abs,t['deg']))-t[key][0])<1e-13
   assert (t[key][0]>0 or t[key][1]<0)
 tight.append(min(s['51'][0] for s in b['windows']))
 wheel=min(t[0] for g in b['geometry'] for row in g['wheel_edges_m'] for t in row)*1000
 assert wheel>0.05 and tight[-1]>0
 lines5.append(['K%02d'%n,str(n)+'/8',2*n,b['foot_lower_mm'][1],*W['angles'],*b['tight'],tight[-1],wheel,','.join(t['axis'] for t in b['windows'] if t['49'][1]<0) or '无'])
print('nominal residual',max(x[0] for x in mx),max(x[1] for x in mx),'proxy',min(margin),'tight',min(tight),'max k/kJ',max(t['kappa'] for t in allg),max(t['kJ'] for t in allg))
print([x[-4:] for x in lines5]);print('left fixed',len(set(tuple(t[4:8]+t[12:14]) for t in lines5)))
