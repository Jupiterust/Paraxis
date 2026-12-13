"""Read-only independent acceptance. No supervisor imports or execution."""
from pathlib import Path
import json,sys,hashlib,subprocess,collections,csv
def check(value,label):
 if not value:raise ValueError(label)
def H(b):return hashlib.sha256(b).hexdigest()
def E(d):return json.dumps(d,sort_keys=True,ensure_ascii=True,separators=(',',':'),allow_nan=False).encode()
def read(p):return json.loads(p.read_bytes())
def stored(x):
 if type(x)==dict:return ['dict',[[k,stored(x[k])] for k in sorted(x)]]
 if type(x) in (list,tuple):return [type(x).__name__,list(map(stored,x))]
 return x
def fixture(row):
 k=row['kind'];t=row['tag'];n=row['i']
 if n<24:
  name,args=[
   ('geometry_ops.lower_closed',dict(target=['empty',int(t)//2],idx=int(t),orig=[],R=[],par={},psi=[])),
   ('geometry_ops.planar_inverse',dict(rel=[],normals=[],par={})),
   ('legacy_terms.distance_components_from_points',dict(design={},world=[],hip=[]))][n%3]
 elif n==24:name,args='geometry_ops.analytic_state',dict(v={},R=[],orig=[],par={})
 elif n<=26:name,args='legacy_terms.inverse',dict(g={'side':t},q=[],load=None)
 elif n<=28:name,args='legacy_terms.geometry',dict(g={'side':t},f={},k={},peer={},n=1025)
 elif n==29:name,args='proof.assemble',dict(z={},raw={})
 else:name,args='proof.bound',dict(z={},w={},report={})
 return name,H(E(stored((name,k,t,args))))
def inventory(folder):
 return {p.relative_to(folder).as_posix():H(p.read_bytes()) for p in sorted(folder.rglob('*')) if p.is_file()}
def unit(home,doc,slot):
 root=read(home/(slot+'.root'));s=root['spec'];D=root['D'];dual=slot=='P02'
 limit=min(s['total'],s['phase'],s['batch'],s['parent_deadline'],s['unit_start']+s['unit_cap_ns'])
 check(D==limit and H(E(s))==root['spec_sha'] and s['slot']==slot,'spec')
 f=home/slot;d=f/'inner';outside=read(f/'outside.json');ex=read(d/'exit.json')
 ids=outside['members'];W=ids['worker'];boss=ids['boss']
 check(boss['parent']==root['pid'] and W['parent']==boss['pid'] and outside['confirmed']<D,'lineage')
 exe=read(doc/'08_environment.json')['exe']
 prefix=[exe,'-I','-S','-B','-X','utf8']
 check(W['command']==subprocess.list2cmdline(prefix+[str(doc/'03_program/worker.py')]) and
       boss['command']==subprocess.list2cmdline(prefix+[str(doc/'03_program/runner.py'),'boss',s['run'],H((doc/'04_program.json').read_bytes()),slot]),'actual commands')
 check(root['pid']==read(home/'E0.seal')['entry'],'registered observer')
 check(set(ids)==({'worker','boss','child'} if dual else {'worker','boss'}),'member set')
 check(outside['account']['total']==len(ids) and not outside['account']['active'] and not outside['ids'],'outer census')
 check(set(outside['events'][-1][2])=={m['pid'] for m in ids.values()},'last census')
 check(all(i[0]=='live' for i in outside['events']) and len(outside['events'])==len(ids),'live census')
 check(not ex['errors'] and not ex['faults'] and not ex['ledger_failed'] and not ex['guard_errors'] and
       ex['root_state']=='CALLS_SEALED' and ex['evidence']['exit_proved'] and not ex['evidence']['stopped']
       and ex['evidence']['confirmed_ns']<D and not ex['census']['ids'] and ex['census']['account']['active']==0
       and ex['census']['account']['total']==1+dual and len(ex['exits'])==1+dual,'inner exit')
 red=read(home/(slot+'.redeemed'))
 check(red['pid']==boss['pid'] and red['sha']==root['spec_sha'] and red['parent']==root['pid'],'redemption')
 for role,member in ids.items():
  y=outside['exits'][role]
  check(y['created']==member['created'] and y['code']==0 and y['at']<D,'generation')
  if role!='boss':
   check(sum(e['pid']==member['pid'] and e['created']==member['created'] and e['exit']==0 for e in ex['exits'])==1,'identity')
   check(y['ended']<outside['exits']['boss']['ended'],'exit order')
 if dual:
  check(ids['child']['parent']==W['pid'] and ids['child']['command']==subprocess.list2cmdline(s['argv'])
        and outside['exits']['child']['ended']<outside['exits']['worker']['ended'],'grandchild')
 expected=read(doc/('10_events.json' if dual else '09_events.json'))
 lines=[];prev=s['chain_tail'];last=s['unit_start']
 for n,b in enumerate((d/'journal.jsonl').read_bytes().splitlines(True),1):
  x=json.loads(b)
  check(x['seq']==n and x['previous']==prev and last<=x['ns']<D and x['deadline']==D and
        all(x[k]==s[k] for k in ('run','key','slot','version','program','mode')),'chain')
  last=x['ns'];prev=H(b);lines.append(x)
 def allof(event):return [x for x in lines if x['event']==event]
 def one(event):
  x,=allof(event);return x
 check(one('unit')['input_sha']==root['spec_sha'] and one('root_reserved')['before']==1 and one('root_started')['ns']<D,'root')
 tail=read(d/'after_flush.json')
 check(tail['head']==prev and last<=tail['after_ns']<D and lines[-1]['event']=='inner_sealed'
       and one('tree_close')['output_sha']==H((d/'exit.json').read_bytes()) and one('tree_close')['confirmed'],'close')
 check(one('created_suspended')['creation']==W['created'] and one('assigned')['pid']==W['pid'] and one('resumed')['pid']==W['pid'],'worker')
 check(len(allof('descendant'))==dual and (not dual or one('descendant')['creation']==ids['child']['created']),'descendant')
 check(set(allof('tree_check')[-1]['ids'])=={v['pid'] for k,v in ids.items() if k!='boss'},'simultaneous')
 who=one('hello')['who'];check(who['pid']==W['pid'],'worker hello')
 witness=[json.loads(b) for b in (f/'profile.jsonl').read_bytes().splitlines()]
 check(all((x['pid'],x['tid'])==(who['pid'],who['tid']) for x in witness),'recorder identity')
 bodies=[x for x in witness if x['event']=='body']
 check(len(bodies)==31 and len(witness)==33+dual,'observed entries')
 if dual:
  a=witness[1]
  check(a['event']=='alias' and a['same'] and a['alias_id']==a['gate_id'] and a['i']==0 and
     a['lineno']==21 and a['source']==s['files']['payload.py'] and a['ns']<bodies[0]['ns'],'alias')
 wires=expected['wire'];seen=allof('worker_seen');writes=allof('write_return');preps=allof('prepared')
 check(len(wires)==192+dual==len(seen) and len(writes)==len(preps)==len(wires)+1,'wire count')
 check(len(list(d.glob('msg_*.json')))==len(wires) and len(list(d.glob('reply_*.bin')))==len(writes),'files')
 check(len(list(d.glob('return_*.json')))==31 and len(list(d.glob('raw_*.json')))==4,'artifacts')
 seqs={'reserve':['RESERVED'],'start':['START_DECIDED'],'entered':['ENTERED'],'return':['RETURNED_DURABLE'],
       'ack':['ACKNOWLEDGED','SEALED'],'received':['DELIVERED']}
 for evt in sum(seqs.values(),[]):check(len(allof(evt))==31,evt)
 check(len(allof('raw_durable'))==4 and one('CALLS_SEALED')['used']==dict(collections.Counter(x['kind'] for x in expected['rows'])),'total')
 tokens={};outputs={};raws={};due=D-s['guard']
 for ix,wr in enumerate(writes):
  data=(d/('reply_%03d.bin'%ix)).read_bytes();r=json.loads(data)
  prep=preps[ix]
  check(prep['message']==wr['message']==H(data) and prep['generated']<=prep['checked']<=prep['ns']<=wr['send_begin']<=wr['send_end']<=wr['ns']<due,'send')
  if ix==0:
   w=witness[0];allowed={n:h for n,h in s['files'].items() if n not in ('jobguard.py','worker.py','supervisor.py')}
   check(w['event']=='config' and w['digest']==H(data) and r['due']==due and r['read']==w['files']==allowed
         and r['key']==s['key'] and r['child']==s['child'] and r['mode']=='EMPTY' and r['argv']==s['argv']
         and w['received']==seen[0]['worker_received'] and w['received']<=w['ns']<=seen[0]['worker_checked'],'config')
   deps=read(doc/'08_dependencies.json')
   check(all(Path(p) in {Path(k) for k in deps} or Path(p)==doc/'03_program/worker.py' for p in w['modules']),'import boundary')
  else:
   hit=seen[ix-1];msg=read(d/('msg_%03d.json'%ix));op=msg['op']
   check(hit['worker_received']==msg['received_ns'] and hit['worker_checked']==msg['checked'] and
         writes[ix-1]['seq']<hit['seq']<prep['seq']<wr['seq'],'linked time')
   check(msg['seq']==hit['wire_seq']==ix==r['seq'] and msg['previous']==hit['previous_reply']==writes[ix-1]['message']
    and msg['pid']==who['pid'] and msg['tid']==who['tid'] and op==r['op']==hit['request_op'] and r['due']==due
    and hit['request_sha']==r['request_sha']==H(E(msg)) and writes[ix-1]['send_begin']<=msg['received_ns']<=msg['checked']<=hit['arrival']<=hit['ns']<=prep['generated'],'wire')
   item=wires[ix-1]
   check((item[0] if isinstance(item,list) else item)==op,'operation')
   if op in seqs:
    i=item[1];row=expected['rows'][i];bind=msg['binding'];name,h=fixture(row)
    check(bind['side']==(row['tag'] if row['tag'] in ['L','R'] else 'LR') and
          bind['turn']==(i//6+1 if i<24 else None) and all(bind[k]==v for k,v in who.items()),'side')
    check(bind['i']==i and bind['kind']==row['kind'] and bind['tag']==row['tag'] and bind['parent_index']==row['parent']
        and bind['input_sha']==h and bind['op_id']==slot+'.'+str(i) and bind['parent']==(slot if row['parent']==-1 else slot+'.'+str(row['parent'])),'binding')
    ev=[x for x in lines[hit['seq']:prep['seq']-1]]
    check([x['event'] for x in ev]==seqs[op] and all(all(x[k]==val for k,val in bind.items()) for x in ev),'transition')
    if op=='reserve':
     tokens[i]=r['value'];check(H(tokens[i].encode())==ev[0]['ticket_hash'] and ev[0]['before']==ev[0]['after']+1,'ticket')
    else:check(tokens[i]==msg['ticket'],'token')
    if op=='start':check(r['value']==tokens[i],'start token')
    if op=='entered':
     b=bodies[i]
     check(b['i']==i and b['entry']==name and b['frame']==name.split('.')[1] and b['sha']==h and
           b['permit']==H(tokens[i].encode()) and msg['received_ns']<=b['consume']<=b['ns']<=msg['checked'],'profile')
    if op=='return':
     bs=(d/('return_%02d.json'%i)).read_bytes()
     check(bs==E(msg['data'])==E(stored(dict(empty=True,kind=row['kind'],tag=row['tag']))) and
          H(bs)==ev[0]['output_sha']==r['value'],'return')
     outputs[i]=H(bs)
    if op=='ack':check(msg['data']==outputs[i] and r['value']=='sealed','ack')
    if op in ('entered','received'):check(r['value'] is True,'receipt')
   elif op=='raw':
    key=item[1];value=msg['data'];b=(d/('raw_'+key+'.json')).read_bytes()
    e=allof('raw_durable')[len(raws)]
    check(msg['name']==key==e['name'] and b==E(value) and H(b)==e['output_sha']==r['value']
          and hit['seq']<e['seq']<prep['seq'],'save')
    if key=='original':check(value==dict(schema='EMPTY31',key=s['key'],adjudicated=False,sides=['L','R'],
       sources=[outputs[i] for i in range(29)],rounds=4,fixture='bilateral',plate=['empty-L','empty-R']),'original')
    elif key=='verdict':check(value==dict(empty_only=True,bounds=raws['bounds'],adjudicated=True),'verdict')
    else:check(value==dict(result=outputs[29 if key=='derivatives' else 30],original=raws['original'],adjudicated=False),'derived')
    raws[key]=H(b)
   else:
    if op=='loaded':check(msg['files']==allowed==one('loaded')['files'],'allowlist')
    if op=='child':check(msg['child']==ids['child']['pid'] and msg['argv']==s['argv'] and msg['parent']==W['pid'],'child link')
    check(r['value'] is True and (op!='end' or msg['count']==31),'other response')
 terminal=one('terminal')['proof']
 check(terminal['op']=='terminal' and terminal['pid']==who['pid'] and terminal['tid']==who['tid'] and witness[-1]['event']=='terminal','receipt identity')
 check(terminal==witness[-1]['receipt'] and terminal['seq']==len(wires) and terminal['previous']==writes[-1]['message']
    and writes[-1]['send_begin']<=terminal['received']<=terminal['verified']<=one('terminal')['ns']<due,'terminal')
 check(sum(x['event']=='unit' for x in lines)==1 and {x['event'] for x in lines}<=
   set('unit armed created_suspended assigned tree_check resumed hello root_reserved root_started prepared write_return worker_seen loaded descendant raw_durable CALLS_SEALED terminal tree_close inner_sealed'.split())|set(sum(seqs.values(),[])),'unexpected event')
 check(len(set(tokens.values()))==31 and not (d/'stderr.txt').read_bytes(),'clean')
 return dict(calls=len(bodies),requests=len(seen),tail=prev,artifact_hashes=inventory(f),
  statuses=dict(program=True,behavior=True,evidence=True,accounting=True,outer=True))
def batch(home,backup,doc,pin):
 def pair(n):
  b=(home/n).read_bytes();check(b==(backup/n).read_bytes(),n)
  return json.loads(b)
 def hashfile(n):return H((home/n).read_bytes())
 check(not any((p/'failed.json').exists() for p in (home,backup)),'failure record')
 a=pair('authority.json');e=pair('E0.json');s0=pair('E0.seal')
 check(H((doc/'JP_AUTH/record.json').read_bytes())==a['pin']==e['pin']==pin,'authorization pin')
 check(a['grant']==read(doc/'JP_AUTH/record.json'),'grant')
 with (doc/'20_规范附件指纹.csv').open(encoding='utf-8-sig',newline='') as stream:
  for row in csv.DictReader(stream):
   p=(doc/row['path']).resolve()
   check(p.is_relative_to(doc) and H(p.read_bytes())==row['sha256'] and p.stat().st_size==int(row['bytes']),'norm')
 check(s0['report']['domain']==e['domain'] and s0['report']['runtime']==read(doc/'08_environment.json'),'runtime')
 for k,n in [('JP','JP_AUTH/JP.txt'),('review','JP_AUTH/A1.txt'),('programs','04_program.json'),
             ('task','19_首批正式执行任务书_V1.0.md'),('norm','20_规范附件指纹.csv')]:
  check(a['grant'][k]==H((doc/n).read_bytes()),k)
 t=a['origin'];phase=e['E1start'];u=0;last=phase;N=10**9
 check(e['origin']==t and t<=s0['seal']<=phase<t+120*N and e['seal_sha']==hashfile('E0.seal'),'freeze')
 for slot,cap in [('P01',36),('P02',40)]:
  r=pair(slot+'.root');s=r['spec'];cl=pair(slot+'.close');time=pair(slot+'.clock')
  b=pair(slot+'.boss');pair(slot+'.redeemed')
  check(pair(slot+'.outer')==read(home/slot/'outside.json'),'independent witness')
  check(s['run']==pin and [s[k] for k in ('total','batch','phase','parent_deadline')]==
      [t+2450*N,t+240*N,phase+120*N,phase+120*N] and s['guard']==7*N and s['unit_cap_ns']==cap*N,'clock levels')
  check(s['chain_tail']==hashfile('E0.json' if slot=='P01' else 'P01.close'),'prefix')
  check(last<=time['anchor']==s['unit_start']<=r['at']<=b['ns']<=cl['finished']<=time['flushed']<time['deadline']==r['D'],'deadline')
  check(cl['verdict']=='PASS' and cl['pin']==pin and cl['audit']==hashfile(slot+'.audit'),'audit')
  check(time['unit_ns']==time['flushed']-time['anchor'],'unit elapsed')
  u+=time['unit_ns'];last=time['flushed']
  result=unit(home,doc,slot)
  check(result==pair(slot+'.audit') and result['tail']==b['head'],'unit replay')
 check(last-phase-u<44*N,'outer')
 return dict(E0=True,P01=True,P02=True,accounting=True,evidence=True,unit_ns=u,
        first_possible_close=last,deadline=min(phase+120*N,t+240*N,t+2450*N,phase+u+44*N))
if __name__=='__main__':
 doc=Path(__file__).resolve().parent.parent
 home,backup=map(Path,sys.argv[1:3])
 result=batch(home,backup,doc,sys.argv[3])
 for n in ('review.json','batch.seal','tail.json'):
  check((home/n).read_bytes()==(backup/n).read_bytes(),'receipt copies')
 check(result==read(home/'review.json'),'result')
 tail=read(home/'tail.json');seal=read(home/'batch.seal')
 receipt=read(Path(sys.argv[4]))
 shell=read(Path(sys.argv[4]+'.seal'))
 check(shell['digest'].lower()==H(Path(sys.argv[4]).read_bytes()) and
       receipt['shell_ticks']<=shell['flushed_ticks'] and shell['flushed_ticks']*100<result['deadline']-seal['start'],'launcher close')
 check(receipt['origin']==seal['start']==read(home/'authority.json')['origin'] and
       0<receipt['shell_ticks']*100<result['deadline']-seal['start'] and receipt['exit']==0,'shell')
 check(seal['result']==H((home/'review.json').read_bytes()) and tail['head']==H((home/'batch.seal').read_bytes())
       and receipt['tail']==H((home/'tail.json').read_bytes()) and receipt['deadline']==result['deadline'] and
       result['first_possible_close']<=seal['sampled']<=tail['confirmed']<=receipt['after_flush']<result['deadline'],'final')
 print(json.dumps(result))
