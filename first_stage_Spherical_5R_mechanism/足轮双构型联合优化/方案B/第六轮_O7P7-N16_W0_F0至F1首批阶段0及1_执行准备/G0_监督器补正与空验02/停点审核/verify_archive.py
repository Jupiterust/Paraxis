"""Read-only review. python -I -B verify_archive.py path.zip"""
import sys,zipfile,hashlib,json
def h(b):return hashlib.sha256(b).hexdigest()
def need(q):
 if not q:raise ValueError('archive mismatch')
with zipfile.ZipFile(sys.argv[1]) as z:
 def read(n):return z.read(n)
 def load(n):return json.loads(read(n))
 m=load('manifest.json')
 need(set(m)|{'manifest.json'}==set(z.namelist()) and len(m)+1==len(z.namelist()))
 for n,x in m.items():
  b=read(n);need(len(b)==x['bytes'] and h(b)==x['sha256'])
 for run in ['run01','run02']:
  head='0'*64;rows=[]
  for i,b in enumerate(read(run+'/journal.jsonl').splitlines(True),1):
   r=json.loads(b);need(r['seq']==i and r['previous']==head);head=h(b);rows.append(r)
  print(run,len(rows),head)
  if run=='run01':need(load('run01/stop.json')['account']['head']==head)
 f=load('freeze.json')
 for n,v in f['files'].items():need(h(read(n))==v)
 for n,v in f['run01'].items():need(h(read('run01/'+n))==v)
 need(rows[0]['freeze_sha']==h(read('freeze.json')))
 need(rows[-1]['output_sha']==h(read('run02/empty_result.json')))
 result=load('run02/empty_result.json')
 need(not result['G0_release'] and result['previous']==rows[-1]['previous'] and not rows[-1]['passed_empty'])
 need(not result['real_slots'] and not result['real_primitives'])
 need([r['event'] for r in rows[-2:]]==['stopped','final'])
 for k in result['passed']:
  seq=[r for r in rows if r['unit']=='empty.'+k]
  a,=[r for r in seq if r['event']=='tree_empty']
  p,=a['processes'];s,=a['termination']
  c,=[r for r in seq if r['event']=='created_suspended']
  need((c['pid'],c['creation'])==(p['pid'],p['created']))
  need(p['exit']==123 and s['result'] and s['request_ns']<=s['api_return_ns']<=p['observed_ns']<=a['confirmed_ns']<=a['ns']<seq[-1]['ns']<a['deadline'])
  need(a['account']['bytes']==48 and not a['account']['active'] and not a['ids'] and a['account']['total']==1)
  need(seq[-1]['event']=='sealed' and not any(x['event']=='resumed' for x in seq))
  print(k,p['pid'],a['confirmed_ns']-s['request_ns'],'ns')
 need(not any(x['scope']=='EMPTY/abort_tree' and x['event']=='tree_empty' for x in rows))
 need(b'PermissionError: nul' in read('run02/abort_tree/stderr.txt'))
 print('STOP: abort_tree evidence missing. Dry acceptance incomplete. Entries:',len(m))
