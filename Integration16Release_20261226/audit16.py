"""Independent review of released evidence, no shared binary or external packages."""
import csv,hashlib,json,binascii,struct,collections,sys,os
from pathlib import Path as P
if not __debug__:raise RuntimeError('assertions required')
r=P(__file__).resolve().parent
def rows(n):
 with (r/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def get(n):return json.loads((r/n).read_text('utf-8-sig'))
def ck(x):return hashlib.sha256(x).hexdigest()
con=get('contract.json');assert not con['hardware_output'] and con['valid']==con['enable']==0
axes=rows('axes15');check=rows('mj19_axes')
for line in check:
 t,=[a for a in axes if a['axis']==line['axis'] and a['plan']=='Pair']
 assert all(line[k]==t[k] for k in ('bus','board','physical','logical','ratio','basis'))
runs=rows('runs');raw=rows('bindings');assert len(set(x['key']for x in raw))==len(raw)==len(runs)==5
files={x['resource']:x['sha256']for x in rows('inputs')}
for a,b in zip(runs,raw):
 assert a['case']==b['case'] and a['run']==b['run'] and int(a['ticks'])==73459 and int(a['frames'])==73459*14
 assert a['rolled']==a['pending']==a['valid']==a['enable']=='0' and a['end_mode']=='2'
 assert float(a['max_error_uNm'])<=6.01 and float(a['max_step_Nm'])<.16
 assert b['binding']==ck(('I16-C/Pair/'+b['source']+'/'+b['grid_mNm']).encode()) and int(b['key'])==int(b['binding'][:7],16)
 if a['case']!='Cpre':assert b['source']==files['MJ19/handoff/'+b['case']+'.npz']
bounds=rows('boundaries');vectors=rows('vectors')
assert len(vectors)==30 and len(bounds)==260
def frames(s,l,ids):
 data=bytes.fromhex(s);assert len(data)==len(ids)*l
 for j,i in enumerate(ids):
  b=data[j*l:(j+1)*l]
  assert binascii.crc_hqx(struct.pack('<H',i)+b[:-2],65535)==int.from_bytes(b[-2:],'little')
  yield b
for line in bounds:
 j=int(line['tick'])
 assert line['issue']==('seed' if j<7 else str(j-7))
 assert line['future']==('DRAIN' if j>73451 else str(j+7))
 assert int(line['pending'])==min(7,73458-j)*6
for x in vectors:
 j=int(x['tick']);run=int(x['run']);b,=[v for v in raw if v['run']==x['run']]
 for h,p in enumerate(frames(x['command_hex'],32,[256,272])):
  assert struct.unpack('<IIII',p[:16])==(run,j,j+7 if j<73452 else 2**32-1,int(b['key']))
  assert p[28]==96+2*(b['grid_mNm']=='10')+(j>73451) and p[29]==h
  if j>73451:assert not any(p[16:28])
 for off,sz,name in [(0x301,24,'feedback_hex'),(0x401,12,'receipt_hex')]:
  for h,p in enumerate(frames(x[name],sz,[off+i//3*16+i%3 for i in range(6)])):
   assert struct.unpack('<II',p[:8])==(run,j)
   assert p[8]==(96 if sz==24 else 192+8*(j<7))+h
   assert p[9]==(3 if sz==24 else (j%11-5)%256)
rx=rows('ingress')
assert [a['case'] for a in rx]==['main','Cpre']
assert all([int(z[k]) for k in ('frames','windows','malformed','accepted_bad','valid','enable')]==[73459*14,73459,1344,0,0,0] for z in rx)
tests=rows('negative');assert len(tests)==1693
for t in tests:
 assert all(int(t[k])==0 for k in 'old_restart pending valid enable'.split())
 code=int(t['rejected']);m=int(t['applied']);assert code in range(3,7)
 if t['mode']=='miss_apply':assert code==6 and m==63^(1<<con['guard_order'].index(t['board']))
 else:assert m==(63 if code==6 else 0)
assert len(rows('sessions'))==33 and all(int(a['opened'])==(int(a['proposed'])>int(a['old_run'])) and a['old_packet_accepted']==a['stale_preload']=='0' for a in rows('sessions'))
assert len(rows('veto'))==192 and all(v['auto_rearm']=='0' for v in rows('veto'))
assert len(rows('arm16'))==66 and sum(int(z['confirmed'])==63 for z in rows('arm16'))==11
power=rows('power_join');assert sum(int(z['snapshots']) for z in power)==16384
assert sum(int(z['RUN'])*int(z['snapshots']) for z in power)==6
assert sum(int(z['session_ok'])*int(z['snapshots']) for z in power)==5
if (r/'power_truth.csv').exists():
 counts=collections.Counter()
 for z in rows('power_truth'):
  ready=all(int(z[k])==1 for k in 'F1 F2 F3 F4 T1 T2 T3 T4 store permit'.split())
  edge,prior=int(z['ACK_rise']),int(z['prior'])
  want=int(ready and ((not prior and not edge) or edge and int(z['iso']) and int(z['zero'])))
  assert (1-want,want,0)==tuple(int(z[k]) for k in ('PRE','RUN','enable'))
  counts[(prior,edge,1-want,want,want*(1-prior))]+=1
 assert counts=={tuple(int(z[k])for k in 'prior ack PRE RUN session_ok'.split()):int(z['snapshots']) for z in power}
ss=rows('timing/schedule');env=[z for z in rows('timing/envelope') if z['case']=='C']
assert len(ss)==len(env)==64 and max(map(lambda x:int(x['end']),ss))==9416
assert min(min(9800-int(z['end_upper']),7500-int(z['ready_upper'])) for z in env)==244
assert [v['changed'] for v in rows('electric/override')]==['F103.1','F106.1','F109.1','F112.1']
assert len(rows('electric/network'))==333 and len(rows('validation'))==24 and all(x['status']=='OPEN' for x in rows('validation'))
mj=rows('mj19_cases');assert len(mj)==32 and sum(int(x['strict']) for x in mj)==22
assert [x['strict'] for x in rows('motion/matrix')]==['1','1','1','1','1','0']
allcases=rows('closedloop')
assert len(allcases)==6
for z in allcases:
 key=z['tag'];assert z['ticks']=='73459' and z['pending']=='0' and z['closed']=='1' and int(z['steps'])==24
 assert float(z['slew'])<.16 and int(z['slew_count'])==0
 assert int(z['strict'])==key.startswith('main')
 assert (float(z['peak_kPa'])>=79)==key.startswith('reverse')
 a=rows('joint/'+key+'/axes');assert len(a)==12
 assert abs(max(float(x['demand_ratio']) for x in a)-float(z['demand']))<1e-8
 assert sum(int(x['clip_ticks'])for x in a)==int(z['flags'])
 assert all(x['axis']=='RN2' for x in a if int(x['clip_ticks']))
 if (r/('window_'+key+'.csv')).exists():
  win=rows('window_'+key)
  assert len(win)==4000 and [int(x['k'])for x in win]==list(range(96000,100000))
  assert sum(int(x['mask'])!=0 for x in win)==int(z['flags'])
  assert max(float(x['kPa'])for x in win)==float(z['peak_kPa'])
  assert min(float(x['t_s'])for x in win if float(x['kPa'])>=79)==float(z['first_over_s'])
 assert max(float(x['kPa']) for x in rows('sample_'+key))==float(z['peak_kPa'])
print('PASS 5 sessions, 30 vector sets, 1693 negative tests, 2688 receive challenges, 16384 power states, 6 closed loops including retained failures')


