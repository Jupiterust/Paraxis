"""Pure integer ledger checks. External authenticated store required. No self-grant."""
from protocol import demand,enc,sha
N=10**9
def ns(x):
 demand(type(x) is int and x>=0,'invalid ns')
 return x
def charges(book):
 # Segments form a complete partition from signed genesis to anchor.
 at=book['genesis'];seen={at[0]};used=set();paid={};stage={}
 ns(at[1])
 for x in book['segments']:
  demand(x['from']==at,'missing prefix or gap')
  a,b=x['from'],x['to'];ns(a[1]);ns(b[1])
  t=x['type'];key=x['group']
  demand(key in book['floors'] and x['stage']==book['floors'][key]['stage'],'floor identity')
  if a[0]!=b[0]:
   demand(t=='bridge' and b[0] not in seen and x['evidence'] and x['upper_proved'] is True,'bridge missing')
   seen.add(b[0]);cost=ns(x['upper_ns'])
  else:
   demand(b[1]>a[1] and t in ('charge','wait','prep','other_formal'),'unexplained')
   cost=b[1]-a[1]
   if t!='charge':
    ident=x['approval']
    demand(ident not in used,'duplicate exclusion')
    auth=book['exclusions'][ident]
    demand(auth['span']==[a,b] and auth['type']==t and auth['JP'] and auth['evidence']
        and auth['sealed_empty'] is True and auth['no_mixed_cost'] is True,'unverified')
    if t!='wait':demand(auth['ledger_ref'] and auth['partition_proved'] is True,'external account')
    used.add(ident);cost=0
  paid[key]=paid.get(key,0)+cost
  at=b
 demand(at==book['anchor'] and paid.keys()==book['floors'].keys(),'incomplete segments')
 for key,cost in paid.items():
  f=book['floors'][key];name=f['stage']
  stage[name]=stage.get(name,0)+max(ns(f['minimum_ns']),cost)
 return stage,sum(stage.values())
def deadlines(seal,approved,authorizer,consume,now,domain):
 # authorizer verifies externally signed chain, trusted origin, floors, partition and all linked evidence.
 demand(authorizer(seal,approved) is True,'authority')
 demand(seal['state']=='AWAITING_REVIEW' and seal['tree_empty'] is True and seal['closed'] is True
        and seal['inflight'] is False and seal['dispatch_off'] is True and seal['tail'] and seal['stop_reason'],'unsealed')
 prior=approved['prior_sha']
 demand(prior==sha(enc(seal)) and approved['tail']==seal['tail'] and approved['prior_run']==seal['run'],'chain')
 old=seal['book'];book=approved['book']
 demand(approved['resolved_history'] is True and approved['next_program'] and approved['input_version'],'version')
 demand(old['genesis']==book['genesis'] and book['segments'][:len(old['segments'])]==old['segments'],'lost prefix')
 for k in ('floors','exclusions'):
  demand(all(book[k][i]==v for i,v in old[k].items()),'rewritten history')
 demand(old['anchor']==seal['closed_at'] and old['anchor'][0]==seal['domain'],'prior close')
 a,t=charges(old);b,total=charges(book)
 demand(seal['used_ns']==[a,t] and approved['used_ns']==[b,total] and total>=t
        and all(b[i]>=n for i,n in a.items()),'counter regression')
 demand(approved['remaining_quota']==seal['remaining_quota'] and
        approved['used_slots']==seal['used_slots'],'quota change')
 demand(approved['run'] not in seal['runs'] and seal['run'] in seal['runs'] and
        approved['id'] not in seal['leases'],'replay')
 anchor=book['anchor'][1];demand(book['anchor'][0]==domain and anchor<=ns(now),'anchor')
 phase=seal['phase'];cap=ns(seal['limits'][phase]);limit=ns(seal['limits']['total'])
 limits=(anchor+cap-b[phase],anchor+limit-total)
 demand(min(limits)-now>7*N,'guard')
 # atomic external CAS binds expected tip + run + lease + exact request; no refund on failure
 demand(consume(prior,approved['id'],approved['run'],sha(enc(approved))) is True,'lease')
 return limits
