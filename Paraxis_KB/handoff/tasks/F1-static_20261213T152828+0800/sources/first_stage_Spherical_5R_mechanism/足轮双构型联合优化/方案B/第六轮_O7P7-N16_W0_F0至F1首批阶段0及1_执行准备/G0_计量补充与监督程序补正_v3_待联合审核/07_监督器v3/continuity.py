"""Integer-ns continuity rules. No clock initialization, persistent store or grant here."""
from protocol import demand,enc,sha
N=10**9
def charge(spans):
 # Total and stage waiting have independent approvals.
 g0=total=0;last={}
 for x in spans:
  domain=x['domain'];a=x['start'];b=x['end']
  demand(isinstance(a,int) and isinstance(b,int) and b>=a,'span')
  demand(domain not in last or last[domain]==a,'gap or duplicate')
  last[domain]=b
  amount=b-a
  for key in ('g0','total'):
   waits=x[key+'_waits'];cur=a;w=0
   for left,right,approval in waits:
    demand(cur<=left<right<=b and approval and x['clearance'][approval][key] and
           x['clearance'][approval]['interval']==[left,right] and x['clearance'][approval]['empty_sealed'],'wait')
    cur=right;w+=right-left
   n=max(x['floor_ns'],amount-w)
   if key=='g0':g0+=n
   else:total+=n
 return g0,total
def deadlines(seal,approved,authorizer,consume,now,domain):
 # External authority must independently authenticate signed records and sequence.
 demand(authorizer(approved) is True,'JP verification')
 demand(seal['state']=='AWAITING_REVIEW' and seal['tree_empty'] and seal['closed'] and
        not seal['inflight'] and seal['dispatch_off'] and seal['tail'] and seal['stop_reason'],'unsealed')
 demand(approved['prior_sha']==sha(enc(seal)) and approved['tail']==seal['tail'] and
        approved['prior_run']==seal['run'] and approved['run']!=seal['run'],'chain')
 demand(approved['next_program'] and approved['input_version'] and approved['domain']==domain,'version')
 demand(approved['total_policy_confirmed'] and approved['resolved_history'],'unresolved')
 if domain!=seal['domain']:
  demand(approved['domain_bridge'] and approved['domain_bridge']['sealed_segments'],'domain')
 demand(approved['remaining_quota']==seal['remaining_quota'],'quota change')
 g,t=approved['used_through_resume_ns']
 demand(seal['g0_ns']<=g<900*N and seal['total_ns']<=t<2700*N,'budget')
 anchor=approved['resume_start_ns']
 demand(approved['anchor_domain']==domain and anchor<=now,'anchor')
 limits=(anchor+900*N-g,anchor+2700*N-t)
 demand(min(limits)-now>7*N,'insufficient guard')
 demand(consume(approved['id'],approved['prior_sha']) is True,'already consumed')
 return limits
