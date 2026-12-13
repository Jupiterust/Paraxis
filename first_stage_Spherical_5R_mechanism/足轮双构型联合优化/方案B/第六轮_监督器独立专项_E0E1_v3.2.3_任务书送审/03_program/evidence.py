"""Read-only independent acceptance. No supervisor imports or execution."""
from pathlib import Path
import json,sys,hashlib,subprocess,collections,csv
def check(value,label):
 if not value:raise ValueError(label)
def H(b):return hashlib.sha256(b).hexdigest()
def E(d):return json.dumps(d,sort_keys=True,ensure_ascii=True,separators=(',',':'),allow_nan=False).encode()
def strict(raw):
 def reject(value):raise ValueError('invalid JSON number: '+value)
 def distinct(items):
  obj={}
  for key,value in items:
   if key in obj:raise ValueError('duplicate JSON key: '+key)
   obj[key]=value
  return obj
 return json.loads(raw.decode('utf-8'),object_pairs_hook=distinct,parse_constant=reject,parse_float=reject)
def read(p):return strict(p.read_bytes())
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
def check_censuses(outside,slot,start,due):
 # Reconstruct the ordered identity prefixes from the independently sealed exits.
 roles=['boss','worker']+(['child'] if slot=='P02' else [])
 ids=outside['members'];rows=outside['events']
 check(set(ids)==set(roles) and len(rows)==len(roles),'census count')
 check(len({x['pid'] for x in ids.values()})==len(ids),'duplicate pid')
 last=start
 for idx,row in enumerate(rows+[outside['final_snapshot']]):
  end=idx==len(roles)
  names=roles[:idx+1]
  expected={k:[ids[k]['pid'],ids[k]['created']] for k in names}
  want=[] if end else sorted(x[0] for x in expected.values())
  tag,t,m,a,info=row
  check(tag==('final' if end else 'live') and info['phase']==('exit' if end else names[-1]),'phase')
  check(E(info['expected'])==E(expected) and info['handles']==sorted(names) and
        E(info['want'])==E(want) and E(sorted(m))==E(want),'live membership')
  check(E(a)==E(dict(total=len(names),active=len(want),terminated=0,bytes=48)),'accounting')
  check(not info['failed'] and not info['missing'] and not info['additional'] and
        'error' not in info and info['flags']==0x0008000C,'census failure or mode')
  check(last<=info['started']<=info['counted']<=info['listed']<=t<=outside['confirmed']<due,'snapshot order')
  if end:
   check(a==outside['account'] and m==outside['ids'] and
         all(t0['at']<=info['started'] for t0 in outside['exits'].values()),'exit snapshot')
  else:
   check(last<=ids[names[-1]]['observed']<=info['started'],'observation order')
  last=t
def check_inner(lines,ex,outside,due):
 # Reconstruct membership from the outer observer, never from the last list.
 ids=outside['members'];dual='child' in ids
 def only(name):
  line,=[x for x in lines if x['event']==name]
  return line
 def account(n,alive):
  return dict(active=alive,total=n,terminated=0,bytes=48)
 def same(x,y,label):check(E(x)==E(y),label)
 w=ids['worker'];born=only('created_suspended');joined=only('assigned')
 resumed=only('resumed');hello=only('hello')
 same(only('armed')['initial'],account(0,0),'inner not empty')
 same([born['pid'],born['creation'],joined['pid'],resumed['pid'],hello['who']['pid']],
      [w['pid'],w['created'],w['pid'],w['pid'],w['pid']],'worker generation')
 scans=[x for x in lines if x['event']=='tree_check']
 children=[x for x in lines if x['event']=='descendant']
 check(len(scans)==1+dual and len(children)==int(dual),'inner prefix count')
 check(born['ns']<=joined['ns']<=scans[0]['ns']<=resumed['ns']<=hello['ns']<=w['observed'],'inner first order')
 roles=['worker']+(['child'] if dual else [])
 if dual:
  c=ids['child'];reg=children[0]
  same([reg['pid'],reg['creation'],reg['parent'],c['parent']],
       [c['pid'],c['created'],w['pid'],w['pid']],'child generation')
  check(w['observed']<=reg['ns']<=scans[1]['ns']<=c['observed'],'inner child order')
 for n,row in enumerate(scans,1):
  want=sorted(ids[r]['pid'] for r in roles[:n])
  check(len(set(want))==n and row['ns']<due,'inner unique')
  same(sorted(row['ids']),want,'inner prefix pids')
  same(row['account'],account(n,n),'inner prefix accounting')
 end=ex['evidence'];final=ex['census']
 same(end['census'],final,'inner final copy')
 same(end['exits'],ex['exits'],'inner exit copy')
 same(final['account'],account(len(roles),0),'inner final accounting')
 same([final['ids'],final['expected']],[[],len(roles)],'inner final members')
 check(not end['errors'] and not end['receipts'] and not ex['termination'],'inner clean')
 check(len(ex['exits'])==len(roles) and
       final['at']<=end['confirmed_ns']<=only('tree_close')['ns']<=outside['exits']['boss']['at']<due,'inner closure')
 for role in roles:
  m=ids[role];x,=[e for e in ex['exits'] if e['pid']==m['pid']]
  same([x['pid'],x['created'],x['initial'],x['joined'],x['exit']],
       [m['pid'],m['created'],m['created'],True,0],'inner exit generation')
  check(m['observed']<=x['observed_ns']<=final['at'],'inner wait')
def check_streams(f,s,outside,lines,witness,D):
 names={'boss':'boss.stderr.bin','worker':'inner/stderr.txt'}
 if s['slot']=='P02':names['child']='child.stderr.bin'
 receipt=read(f/'stderr.complete.json')
 meta={k:s[k] for k in ('run','slot','key','version')}
 records=receipt['streams']
 check(E(receipt)==E(dict(meta,streams=records)) and
       set(records)==set(names)==set(outside['members'])==set(outside['exits']),'stderr identity')
 check(('child' in names)==(f/'child.stderr.bin').exists(),'child stderr scope')
 birth,=[x for x in lines if x['event']=='created_suspended']
 claimed={'boss':outside['boss_stderr_id'],'worker':birth['stderr_id']}
 check(E(witness[0]['stderr_id'])==E(claimed['worker']),'worker fd2')
 child=witness[-1]['child_stream']
 if 'child' in names:
  claimed['child']=child['file_id']
  check(E(child)==E(dict(pid=outside['members']['child']['pid'],file_id=claimed['child'],
        closed=True,length=0)),'child stderr binding')
 else:check(child is None,'unexpected child stream')
 last=outside['confirmed'];distinct=set()
 for role,name in names.items():
  path=f/name
  check(path.is_file() and not path.is_symlink() and path.resolve()==path.absolute(),'stderr file')
  raw=path.read_bytes()
  r=records[role];m=outside['members'][role];end=outside['exits'][role]
  fid=claimed[role]
  check(type(fid)==list and len(fid)==2 and all(type(n)==int for n in fid)
        and fid[1]>0 and tuple(fid) not in distinct,'stderr file identity')
  distinct.add(tuple(fid))
  check(type(r['begin'])==type(r['done'])==int and
        end['at']<=last<=r['begin']<=r['done']<D,'stderr completion time')
  expected=dict(role=role,path=name,pid=m['pid'],created=m['created'],file_id=fid,
       exit_at=end['at'],begin=r['begin'],done=r['done'],eof=True,length=len(raw),sha256=H(raw))
  check(E(expected)==E(r) and raw==b'','stderr incomplete or nonempty')
  last=r['done']
 return H((f/'stderr.complete.json').read_bytes())
def unit(home,doc,slot):
 root=read(home/(slot+'.root'));s=root['spec'];D=root['D'];dual=slot=='P02'
 limit=min(s['total'],s['phase'],s['batch'],s['parent_deadline'],s['unit_start']+s['unit_cap_ns'])
 check(D==limit and H(E(s))==root['spec_sha'] and s['slot']==slot,'spec')
 f=home/slot;d=f/'inner';outside=read(f/'outside.json');ex=read(d/'exit.json')
 ids=outside['members'];W=ids['worker'];boss=ids['boss']
 check(boss['parent']==root['pid'] and W['parent']==boss['pid'] and outside['confirmed']<D,'lineage')
 env=read(doc/'08_environment.json');exe=env['exe'];prog=read(doc/'04_program.json')
 check(s['mode']=='EMPTY' and s['version']=='3.2.3' and s['key']=='EMPTY/E01/'+slot and
       s['child']==('normal' if dual else 'none') and s['runtime']==env['version'] and
       s['python']==env['python_sha'] and s['program']==prog['supervisor.py'] and
       s['capture']==str(Path(env['primary'])/slot/'profile.jsonl') and
       s['folder']==str(Path(env['primary'])/slot/'inner') and s['emergency']==env['backup'],'frozen spec')
 paths=['protocol.py','ports.py','payload.py','jobguard.py','worker.py','supervisor.py',
        'empty/geometry_ops.py','empty/legacy_terms.py','empty/proof.py']
 check(s['files']=={n:prog[n] for n in paths},'frozen sources')
 prefix=[exe,'-I','-S','-B','-X','utf8']
 check(W['command']==subprocess.list2cmdline(prefix+[str(doc/'03_program/worker.py')]) and
       boss['command']==subprocess.list2cmdline(prefix+[str(doc/'03_program/runner.py'),'boss',s['run'],H((doc/'04_program.json').read_bytes()),slot]),'actual commands')
 check(s['argv']==[exe,'-I','-S','-B','-c',
       'import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();sys.exit(0) if sys.stdin.buffer.read(1)==b"Q" else time.sleep(240)'],'child command')
 check(root['pid']==read(home/'E0.seal')['entry'],'registered observer')
 check(set(ids)==({'worker','boss','child'} if dual else {'worker','boss'}),'member set')
 check_censuses(outside,slot,s['unit_start'],D-s['guard'])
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
  x=strict(b)
  check(x['seq']==n and x['previous']==prev and last<=x['ns']<D and x['deadline']==D and
        all(x[k]==s[k] for k in ('run','key','slot','version','program','mode')),'chain')
  last=x['ns'];prev=H(b);lines.append(x)
 def allof(event):return [x for x in lines if x['event']==event]
 def one(event):
  x,=allof(event);return x
 check(one('unit')['input_sha']==root['spec_sha'] and one('root_started')['ns']<D,'root')
 for ev in ('unit','root_reserved'):
  check(E([one(ev)['before'],one(ev)['after']])==b'[1,0]','one root 1 to 0')
 check(one('unit')['dependencies']==s['files'] and one('unit')['start']==s['unit_start'] and
       one('unit')['due']==D-s['guard'] and one('unit')['guard']==s['guard'],'unit identity')
 tail=read(d/'after_flush.json')
 check(tail['head']==prev and last<=tail['after_ns']<D and lines[-1]['event']=='inner_sealed'
       and one('tree_close')['output_sha']==H((d/'exit.json').read_bytes()) and one('tree_close')['confirmed'],'close')
 check(one('created_suspended')['creation']==W['created'] and one('assigned')['pid']==W['pid'] and one('resumed')['pid']==W['pid'],'worker')
 check(len(allof('descendant'))==dual and (not dual or one('descendant')['creation']==ids['child']['created']),'descendant')
 check(set(allof('tree_check')[-1]['ids'])=={v['pid'] for k,v in ids.items() if k!='boss'},'simultaneous')
 who=one('hello')['who'];check(who['pid']==W['pid'] and type(who['tid']) is int and who['tid']>0,'worker hello')
 identity={k:s[k] for k in ('run','slot','key','mode','version','program')}
 identity.update(who)
 witness=[strict(b) for b in (f/'profile.jsonl').read_bytes().splitlines()]
 check_inner(lines,ex,outside,D-s['guard'])
 check(E(read(home/(slot+'.boss'))['stderr_id'])==E(outside['boss_stderr_id']),'boss fd2')
 stream_hash=check_streams(f,s,outside,lines,witness,D)
 check(all((x['pid'],x['tid'])==(who['pid'],who['tid']) for x in witness),'recorder identity')
 bodies=[x for x in witness if x['event']=='body']
 check([x['event'] for x in witness]==['config']+['alias']*dual+['body']*31+['terminal'],'profile order')
 check([x['i'] for x in bodies]==list(range(31)) and all(a['ns']<=b['ns'] for a,b in zip(witness,witness[1:])),'ordered entries')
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
 limits=dict(lower_closed=8,planar_inverse=8,proxy_from_points=8,analytic_state=1,n16_inverse=2,n16_proxy=2,assemble=1,bound=1)
 left=limits.copy()
 check(one('inner_sealed')['used']==one('CALLS_SEALED')['used']==limits,'eight quotas')
 order='unit armed created_suspended assigned tree_check resumed hello root_reserved root_started prepared write_return'.split()
 control={'loaded':['loaded'],'child':['descendant','tree_check'],'raw':['raw_durable'],'end':['CALLS_SEALED']}
 for item in wires:
  op=item[0] if type(item)==list else item
  order+=['worker_seen']+(seqs[op] if op in seqs else control[op])+['prepared','write_return']
 order+=['terminal','tree_close','inner_sealed']
 check(order==[x['event'] for x in lines],'entire journal order')
 tokens={};outputs={};raws={};due=D-s['guard']
 for ix,wr in enumerate(writes):
  data=(d/('reply_%03d.bin'%ix)).read_bytes();r=strict(data)
  prep=preps[ix]
  check(prep['message']==wr['message']==H(data) and prep['generated']<=prep['checked']<=prep['ns']<=wr['send_begin']<=wr['send_end']<=wr['ns']<due,'send')
  if ix==0:
   w=witness[0];allowed={n:h for n,h in s['files'].items() if n not in ('jobguard.py','worker.py','supervisor.py')}
   check(w['event']=='config' and w['digest']==H(data) and r['due']==due and r['read']==w['files']==allowed
         and r['key']==s['key'] and r['child']==s['child'] and r['mode']=='EMPTY' and r['argv']==s['argv']
         and w['received']==seen[0]['worker_received'] and w['received']<=w['ns']<=seen[0]['worker_checked'],'config')
   check(E(r)==E(dict(mode='EMPTY',key=s['key'],read=allowed,child=s['child'],binding=identity,
     due=due,argv=s['argv'],python=env['python_sha'],runtime=env['version'],capture=s['capture'])) and
     w['key']==s['key'] and wr['send_begin']<=w['received'],'initial identity')
   deps=read(doc/'08_dependencies.json')
   check(all(Path(p) in {Path(k) for k in deps} or Path(p)==doc/'03_program/worker.py' for p in w['modules']),'import boundary')
  else:
   hit=seen[ix-1];msg=read(d/('msg_%03d.json'%ix));op=msg['op']
   check(hit['worker_received']==msg['received_ns'] and hit['worker_checked']==msg['checked'] and
         writes[ix-1]['seq']<hit['seq']<prep['seq']<wr['seq'],'linked time')
   check(hit['child_index']==msg.get('binding',{}).get('i'),'request index')
   check(msg['seq']==hit['wire_seq']==ix==r['seq'] and msg['previous']==hit['previous_reply']==writes[ix-1]['message']
    and msg['pid']==who['pid'] and msg['tid']==who['tid'] and op==r['op']==hit['request_op'] and r['due']==due
    and hit['request_sha']==r['request_sha']==H(E(msg)) and writes[ix-1]['send_begin']<=msg['received_ns']<=msg['checked']<=hit['arrival']<=hit['ns']<=prep['generated'],'wire')
   item=wires[ix-1]
   check((item[0] if isinstance(item,list) else item)==op,'operation')
   if op in seqs:
    i=item[1];row=expected['rows'][i];bind=msg['binding'];name,h=fixture(row)
    check(bind['side']==(row['tag'] if row['tag'] in ['L','R'] else 'LR') and
          bind['turn']==(i//6+1 if i<24 else None) and all(bind[k]==v for k,v in identity.items()),'side')
    check(bind['i']==i and bind['kind']==row['kind'] and bind['tag']==row['tag'] and bind['parent_index']==row['parent']
        and bind['input_sha']==h and bind['op_id']==slot+'.'+str(i) and bind['parent']==(slot if row['parent']==-1 else slot+'.'+str(row['parent'])),'binding')
    check(bind['parent_type']==('ROOT' if row['parent']==-1 else expected['rows'][row['parent']]['kind']),'parent type')
    ev=[x for x in lines[hit['seq']:prep['seq']-1]]
    check([x['event'] for x in ev]==seqs[op] and all(all(x[k]==val for k,val in bind.items()) for x in ev),'transition')
    if op=='reserve':
     k=row['kind'];quota=left[k]
     check(quota>0 and E([ev[0]['before'],ev[0]['after']])==E([quota,quota-1]),'debit by class')
     left[k]-=1
     tokens[i]=r['value'];check(H(tokens[i].encode())==ev[0]['ticket_hash'],'ticket')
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
 check(all(x==0 for x in left.values()),'unspent quota')
 terminal=one('terminal')['proof']
 check(terminal['op']=='terminal' and terminal['pid']==who['pid'] and terminal['tid']==who['tid'] and witness[-1]['event']=='terminal','receipt identity')
 check(terminal==witness[-1]['receipt'] and terminal['seq']==len(wires) and terminal['previous']==writes[-1]['message']
    and writes[-1]['send_begin']<=terminal['received']<=terminal['verified']<=witness[-1]['ns']<=one('terminal')['ns']<due,'terminal')
 check(sum(x['event']=='unit' for x in lines)==1 and {x['event'] for x in lines}<=
   set('unit armed created_suspended assigned tree_check resumed hello root_reserved root_started prepared write_return worker_seen loaded descendant raw_durable CALLS_SEALED terminal tree_close inner_sealed'.split())|set(sum(seqs.values(),[])),'unexpected event')
 check(len(set(tokens.values()))==31 and not (d/'stderr.txt').read_bytes(),'clean')
 return dict(stderr_sha=stream_hash,root=[1,0],remaining=left,events=len(order),terminal_ns=witness[-1]['ns'],calls=len(bodies),requests=len(seen),tail=prev,artifact_hashes=inventory(f),
  statuses=dict(program=True,behavior=True,evidence=True,accounting=True,outer=True))
def batch(home,backup,doc,pin,prefix_only=False):
 hashes={}
 def pair(n):
  b=(home/n).read_bytes();check(b==(backup/n).read_bytes(),n)
  hashes[n]=H(b)
  return strict(b)
 def hashfile(n):return H((home/n).read_bytes())
 check(not any((p/'failed.json').exists() for p in (home,backup)),'failure record')
 a=pair('authority.json');e=pair('E0.json');s0=pair('E0.seal')
 check(H((doc/'JP_AUTH/record.json').read_bytes())==a['pin']==e['pin']==pin,'authorization pin')
 g=read(doc/'JP_AUTH/record.json')
 policy=dict(project='Paraxis-Supervisor-E01-v323',edition='1.3',phases=['E0','E1'],
  units={'P01':[1,1,0,31,192,36],'P02':[1,1,1,31,193,40]},trees=2,
  seconds=[2450,240,120,120,44],lead=7,repeat=False,stop='first_failure_or_P02',
  forbid=['robot','real_data','E2-E7','recovery','debug','injection','retry','alternative'])
 check(E(a['grant'])==E(g) and E(g['policy'])==E(policy) and g['decision']=='JP_AUTHORIZE_E0_E1_ONCE'
       and set(g)==set('policy JP review programs task norm decision'.split()),'grant')
 for fn,marker in [('JP.txt','jp_authorize_e0_e1_once'),('A1.txt','a1_review_pass_e0_e1')]:
  raw=(doc/'JP_AUTH'/fn).read_text(encoding='utf-8-sig').lower()
  check(marker in raw and all(g[k] in raw for k in ('task','norm','programs')),'record reference')
 with (doc/'20_规范附件指纹.csv').open(encoding='utf-8-sig',newline='') as stream:
  for row in csv.DictReader(stream):
   p=(doc/row['path']).resolve()
   check(p.is_relative_to(doc) and H(p.read_bytes())==row['sha256'] and p.stat().st_size==int(row['bytes']),'norm')
 check(s0['report']['domain']==e['domain'] and s0['report']['runtime']==read(doc/'08_environment.json'),'runtime')
 for k,n in [('JP','JP_AUTH/JP.txt'),('review','JP_AUTH/A1.txt'),('programs','04_program.json'),
             ('task','19_首批正式执行任务书_V1.3.md'),('norm','20_规范附件指纹.csv')]:
  check(a['grant'][k]==H((doc/n).read_bytes()),k)
 t=a['origin'];confirm=pair('E0.confirm');phase=confirm['E1start'];u=0;last=phase;N=10**9
 q=a['qpc'];S=q['S'];A=q['A'];B=q['B']
 check(q['hz']==10_000_000 and 0<S<=A<=B<=q['post']<=a['written'] and t==A-(B-S) and
       a['deadline']==dict(total=t+2450*N,batch=t+240*N,stage=t+120*N),'clock bridge')
 check(confirm['E0_sha']==hashfile('E0.json') and confirm['deadline']==s0['deadline']==t+120*N and
       s0['status']=='admitted' and s0['seal']<=e['prepared']<=phase and q['hz']==e['domain']['frequency'],'E0 readback')
 check(e['origin']==t and t<=s0['seal']<=phase<t+120*N and e['seal_sha']==hashfile('E0.seal'),'freeze')
 for slot,cap in [('P01',36),('P02',40)]:
  if slot=='P02':
   if prefix_only:return dict(pin=pin,slot='P01',hashes=dict(hashes),flushed=last,unit_ns=u)
   gate=pair('P01.release')
   check(gate['hashes']=={k:h for k,h in hashes.items() if k!='P01.release'} and
         gate['slot']=='P01' and gate['pin']==pin and gate['flushed']==last and
         gate['unit_ns']==u and last<=gate['checked']<phase+u+44*N,'prefix release')
   last=gate['checked']
  check(not any((p/(slot+'.exception')).exists() for p in (home,backup)),'boss failure')
  r=pair(slot+'.root');s=r['spec'];cl=pair(slot+'.close');time=pair(slot+'.clock')
  b=pair(slot+'.boss');red=pair(slot+'.redeemed')
  check(b['pid']==red['pid'] and r['pid']==s0['entry'] and r['at']<=red['at']<=b['ns']<=read(home/slot/'outside.json')['confirmed']<=cl['finished'] and
        time['anchor']<phase+u+44*N and cl['D']==r['D'] and time['close_sha']==hashfile(slot+'.close'),'generation and timing')
  check(E(pair(slot+'.outer'))==(home/slot/'outside.json').read_bytes(),'independent witness')
  check(s['run']==pin and [s[k] for k in ('total','batch','phase','parent_deadline')]==
      [t+2450*N,t+240*N,phase+120*N,phase+120*N] and s['guard']==7*N and s['unit_cap_ns']==cap*N,'clock levels')
  check(s['chain_tail']==hashfile('E0.json' if slot=='P01' else 'P01.release'),'prefix')
  check(last<=time['anchor']==s['unit_start']<=r['at']<=b['ns']<=cl['finished']<=time['flushed']<time['deadline']==r['D'],'deadline')
  check(cl['verdict']=='PASS' and cl['pin']==pin and cl['audit']==hashfile(slot+'.audit'),'audit')
  check(time['unit_ns']==time['flushed']-time['anchor'],'unit elapsed')
  u+=time['unit_ns'];last=time['flushed']
  result=unit(home,doc,slot)
  check(max(row['done'] for row in read(home/slot/'stderr.complete.json')['streams'].values())<=cl['finished'],'stderr before close')
  check(E(result)==E(pair(slot+'.audit')) and result['tail']==b['head'],'unit replay')
  check(not any((p/'failed.json').exists() or (p/(slot+'.exception')).exists() for p in (home,backup)),'late failure')
  check(last-phase-u<44*N,'periphery prefix')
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
 auth=read(home/'authority.json');q=auth['qpc'];N=10**9
 S=q['S'];origin=auth['origin'];phase=read(home/'E0.confirm')['E1start']
 clocks=[read(home/(slot+'.clock')) for slot in ('P01','P02')]
 D=result['deadline'];base=min(origin+2450*N,origin+240*N,phase+120*N)
 limits=[('E0',origin+120*N,q['post']),('outer0',min(base,phase+44*N),phase)]
 elapsed=0
 for i,c in enumerate(clocks,1):
  elapsed+=c['unit_ns']
  limits.extend([('P0'+str(i),c['deadline'],c['anchor']),('outer'+str(i),min(base,phase+44*N+elapsed),c['flushed'])])
 check(len(receipt['arrivals'])==len(limits) and limits[-1][1]==D,'notice count')
 prior=S+120*N;last=S
 for rec,(label,limit,begin) in zip(receipt['arrivals'],limits):
  check(rec['phase']==label and rec['limit']==limit and begin<=rec['at']<=rec['arrival']<min(prior,limit)
        and last<=rec['arrival'],'host deadline transitions')
  prior=limit;last=rec['arrival']
 check(receipt['qpc']==q and receipt['origin']==seal['start']==origin and receipt['exit']==0 and receipt['stderr']==''
       and seal['stage']==phase and seal['units_ns']==elapsed==result['unit_ns'],'shell')
 check(shell['digest'].lower()==H(Path(sys.argv[4]).read_bytes()) and shell['deadline']==seal['deadline']==D,'console seal')
 import re
 match=re.fullmatch(r'E01_SHELL_EXIT_OK qpc_ns=([0-9]+) seal=([A-F0-9]{64})\r?\n?',Path(sys.argv[5]).read_bytes().decode('utf-8-sig'))
 check(match is not None and match[2].lower()==H(Path(sys.argv[4]+'.seal').read_bytes()),'host final line')
 end_ns=int(match[1])
 check(last<=receipt['host_ns'] and receipt['after_flush']<=receipt['host_ns']<=shell['readback_ns']<=end_ns<D,'absolute shell finish')
 check(seal['result']==H((home/'review.json').read_bytes()) and tail['head']==H((home/'batch.seal').read_bytes())
       and receipt['tail']==H((home/'tail.json').read_bytes()) and receipt['deadline']==D and
       result['first_possible_close']<=seal['sampled']<=tail['confirmed']<=receipt['after_flush']<D,'final')
 print(json.dumps(dict(result=result,observed_ns=end_ns,slack_ns=D-end_ns)))
