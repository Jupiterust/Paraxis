"""Offline standalone checks. C tests optional when library unavailable."""
from common import *
if '--write'in sys.argv and not (root/'adapter15.dll').exists():raise SystemExit('compile the host library first')
def rows(n):return read(root/(n+'.csv'))
lib=root/'adapter15.dll'
parse=openlib(lib)if lib.exists() else None
mapping=rows('mapping')
for plan in ('Pair','U27'):
 m=[r for r in mapping if r['plan']==plan]
 assert len(m)==12 and {r['axis']for r in m}==set(axes)
 for r in m:
  w=int(r['wire']);b=r['board'];s=int(r['slot'])
  assert int(r['guard_index'])==order.index(b)and b==wire[w]and s//2==w%3
  assert r['axis']==axes[slot[6*(w//3)+s]]
  assert (r['physical']!=r['logical'])==b.startswith('R')
clocks={int(r['phase']):tuple(int(r[j])for j in ('ready','done','end','ctrl','bound_us'))for r in rows('schedule')}
fixture=rows('fixtures');history=rows('replay')
assert len(fixture)==142 and len(history)==14
assert sum(int(r['ticks'])for r in history)==105822 and sum(int(r['confirmed'])for r in history)==105818
assert [(r['case'],r['last_link_bits'],r['last_board_mask'])for r in history if int(r['last_link_bits'])]==[(n,'1056','16')for n in ('F_drop','F_miss','R_miss','R_stale')]
assert sum(int(r['legacy_mode'])>=4 for r in history)==8
def ref(seq,raw,budget,expected):
 if len(raw)%31 or len(raw)>24*31 or seq>=60000 or expected!=seq:return 4096,63,(0,)*36
 err=0;mask=0;times={};last=[0,0];fb={}
 ready,done,end,comp,bound=budget
 ids={(lane+1,0x301+lane*16+j+w*256,4 if w else 12):(3*lane+j,w)for lane,j,w in itertools.product(range(2),range(3),range(2))}
 for lane,id,dlc,t,good,b in struct.iter_unpack('<BHBHB24s',raw):
  k=ids.get((lane,id,dlc))
  if k is None or good!=1:err|=1;mask=63;continue
  j,w=k;f=0
  if t<last[lane-1] or not ((5450<=t<=9800)if w else (0<t<=7500)):f|=2
  last[lane-1]=t
  if k in times:f|=4
  times[k]=t
  if int.from_bytes(b[:2],'little')!=seq:f|=32
  if w:
   if b[3]!=17+j:f|=512
   if b[2]>>6!=3:f|=1024
   if abs((b[2]+32)%64-32)>5:f|=256
  else:
   fb[j]=b
   if struct.unpack_from('<H',b,2)[0]!=(seq-1)%65536:f|=32
   if b[4:8]!=bytes([0,0,16,0])or b[20:22]!=bytes([255]*2):f|=64
   if binascii.crc_hqx(struct.pack('<H',id)+b[:22],65535)!=int.from_bytes(b[22:],'little'):f|=16
   y=decode(bytes(96)+b*6)
   if any(v in y[n*12:n*12+12]for n,v in enumerate((-131072,-32768,-8192))):f|=128
  if f:err|=f;mask|=1<<order.index(wire[j])
 for j,w in set(ids.values())-times.keys():err|=8;mask|=1<<order.index(wire[j])
 late=sum(w and t>ready for (j,w),t in times.items())
 bad=bound>5 or not 1<=comp<=2180 or not (ready<=min(7500,done)and done+60<=end<=9800 and end>=ready+comp+100+late*50)
 if len(times)==12:
  for kind,cost,tail,cut in [(0,210,100,ready),(1,50,40,done)]:
   q=0
   for t in sorted(t for (j,w),t in times.items()if w==kind):q=max(t,q)+cost
   bad|=q+tail>cut
 if bad:err|=2048;mask=63
 return err,mask,(0,)*36 if err else decode(bytes(96)+b''.join(fb[j]for j in range(6)))
def trial(seq,raw,budget,expected):
 z=ref(seq,raw,budget,expected)
 if parse:assert z==parse(seq,raw,budget,expected),z
 return z
for r in fixture:
 s=int(r['seq']);f,m,v=trial(s,bytes.fromhex(r['packet_hex']),clocks[s%64],s)
 assert (f,m,struct.pack('<36i',*v).hex())==(int(r['fault_bits']),int(r['board_mask']),r['count_hex'])
out=[]
for s in (0,63):
 src=next(bytes.fromhex(r['packet_hex'])for r in fixture if r['case']=='F_band'and int(r['seq'])==s)
 frags=[bytearray(src[i:i+31])for i in range(0,len(src),31)]
 for j in range(6):
  for kind in ['normal','bad_id','bad_lane','bad_dlc','transport','drop_fb','drop_ack','dup_fb','dup_ack','corrupt','prior','flags','q_min','dq_min','tau_min','ack_stale','tag','one_axis','plus5','minus5','plus6','minus6','early_ack','late_ack','late_fb','session_tick','bad_bound','ctrl_over','late_commit','short','slot_swap']:
   a=[r[:]for r in frags];p=next(r for r in a if r[3]==12 and r[0]==1+j//3 and r[1]==1+16*(j//3)+j%3)
   q=next(r for r in a if r[3]==4 and r[0]==1+j//3 and r[1]==1+16*(j//3)+j%3)
   budget=list(clocks[s]);expect=s
   if kind=='bad_id':p[1]=99
   elif kind=='bad_lane':p[0]=3-p[0]
   elif kind=='bad_dlc':p[3]=8
   elif kind=='transport':p[6]=0
   elif kind.startswith('drop'):a.remove(q if kind.endswith('ack')else p)
   elif kind.startswith('dup'):
    u=q if kind.endswith('ack')else p;a.insert(a.index(u),u[:])
   elif kind=='corrupt':p[15]^=1
   elif kind=='prior':p[9]^=1
   elif kind=='flags':p[11]^=1
   elif kind.endswith('_min'):
    b=['q_min','dq_min','tau_min'].index(kind)
    p[15:21]=(1<<[17,33,47][b]).to_bytes(6,'little')
   elif kind=='slot_swap':p[15:21],p[21:27]=p[21:27],p[15:21]
   elif kind=='ack_stale':q[7]^=1
   elif kind=='tag':q[10]^=1
   elif kind=='one_axis':q[9]&=127
   elif kind.startswith(('plus','minus')):q[9]=192+(int(kind[-1])*(1 if kind.startswith('plus')else -1))%64
   elif kind=='early_ack':q[4:6]=struct.pack('<H',5449)
   elif kind=='late_ack':q[4:6]=struct.pack('<H',9801)
   elif kind=='late_fb':p[4:6]=struct.pack('<H',7501)
   elif kind=='session_tick':expect=s+1
   elif kind=='bad_bound':budget[4]=6
   elif kind=='ctrl_over':budget[3]=2181
   elif kind=='late_commit':budget[2]=9801
   if kind in ('slot_swap','prior','flags','q_min','dq_min','tau_min'):p[29:31]=struct.pack('<H',binascii.crc_hqx(p[1:3]+p[7:29],65535))
   data=b''.join(a)
   if kind=='short':data=data[:-1]
   f,m,v=trial(s,data,budget,expect)
   expected='ACCEPT'if kind in ('normal','plus5','minus5','slot_swap')else 'REJECT'
   actual='REJECT'if f else 'ACCEPT';assert expected==actual,(s,j,kind,f)
   out.append(dict(id=f'{s}-{wire[j]}-{kind}',seq=s,phase=s%64,wire=j,board=wire[j],fault_bits=f,board_mask=m,expect=expected,observed=actual,valid=0,enable=0,case=kind,semantic_open=int(kind=='slot_swap'),changed=int(src!=data)))
emit('challenge',out)
print('PASS C+Python'if parse else 'PASS Python only',len(out),'challenges',sum(int(r['fault_bits'])>0 for r in out),'rejects',len(fixture),'fixtures')

