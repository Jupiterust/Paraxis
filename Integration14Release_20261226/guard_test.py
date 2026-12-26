from pathlib import Path as P
import ctypes as c,itertools,json,sys,numpy as np
if not __debug__:raise ValueError()
dll=c.CDLL(str(P('guard14.dll').resolve()))
probe=dll.observe14
probe.argtypes=[c.c_uint32,c.c_void_p,c.c_void_p]
probe.restype=c.c_uint32
def check(x):
 assert x.shape==(len(x),6,24) and x.dtype==np.uint8 and x.flags.c_contiguous
 z=np.empty((len(x),8),dtype=np.uint32)
 a=probe(len(x),x.ctypes.data,z.ctypes.data)
 v=x==1
 tr=~v[:,:,:8].all(2);tr[:,[0,1,2,4]]|=~v[:,[0,1,2,4],8:12].all(2)
 lat=np.logical_or.accumulate(tr);w=lat&v[:,:,12]
 ok=v[:,:,13:21].all(2)&w
 later=np.logical_or.accumulate(np.logical_or.accumulate(ok)&~ok)
 def bits(b):return b @ (1<<np.arange(b.shape[1]))
 expected=np.stack([bits(tr),bits(lat),bits(ok),bits((w[:,:,None]&v[:,:,21:23]).reshape(len(x),12)),bits(w&v[:,:,23]),bits(later)],axis=1)
 assert np.array_equal(z[:,:6],expected)and not z[:,6:].any() and a==expected[-1,1]
 return z
assert probe(0,None,None)==64
k=0
for b in (0,3,5):
 n=12 if not b else 8
 rows=np.array(list(itertools.product(range(3),repeat=n)),dtype=np.uint8)
 for j in range(0,len(rows),4096):
  chunk=rows[j:j+4096];x=np.ones((len(chunk),6,24),np.uint8);x[:,b,:n]=chunk
  x[:,:,12:]=2
  r=check(x);assert not r[:,2:6].any();k+=len(chunk)
x=np.ones((9,6,24),np.uint8);x[:,:,12:]=2
x[1,3,1]=0;x[2,5,3]=255;x[3:,3,12:21]=1;x[4:,3,21]=1;x[5:,3,22]=1;x[6:,3,23]=1;x[7,3,16]=0;x[8,3,12]=2
z=check(x)
assert list(z[:,1])==[0,8]+[40]*7 and z[3,2]==8 and z[3,3]==0 and z[4,3]==64 and z[5,3]==192 and z[6,4]==8 and z[7,5]==8 and not z[8,2:5].any()
x=np.ones((4096,6,24),np.uint8);x[0,:,0]=0;x[:,:,12:]=(((np.arange(4096)[:,None]>>np.arange(12))&1)[:,None,:])
check(x)
out={'health_snapshots':k,'witness_snapshots':4096,'trace_fields':'fault latch quiet pair_torque_loss support evidence_lost valid enable','synthetic':z.tolist(),'valid':0,'enable':0}
p=P('guard_test.json')
if '--write'in sys.argv:p.write_text(json.dumps(out,indent=2))
else:assert out==json.loads(p.read_text())
print('Observer OK',k)
