from pathlib import Path
import itertools,io,os,sys,struct,csv,hashlib,ctypes as ct,binascii
if not __debug__:raise RuntimeError('assertions required')
root=Path(__file__).resolve().parent
def read(path):
 with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def sha(path):
 with path.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def emit(name,rows):
 s=io.StringIO();w=csv.DictWriter(s,rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 f=root/(name+'.csv');v=s.getvalue().encode()
 if '--write'in sys.argv:f.write_bytes(v)
 else:assert f.read_bytes()==v,name
wire=['F1','F2','R1','F3','R3','R2']
order=['F1','F2','F3','R1','R2','R3']
axes='LM1 LM2 LM3 LM4 LN1 LN2 RM1 RM2 RM3 RM4 RN1 RN2'.split()
slot=[3,0,2,1,4,5,7,6,11,10,9,8]
def decode(data):
 d=[0]*36
 for j,a in enumerate(slot):
  k=96+j//2*24+8+j%2*6;v=int.from_bytes(data[k:k+6],'little')
  for n,b in enumerate((18,16,14)):
   p=v%(1<<b);v>>=b
   d[12*n+a]=p-(1<<b)if p>=(1<<(b-1))else p
 return tuple(d)
def frames(seq,data,ack,t):
 out=[]
 ack={i:p for i,rx,p in struct.iter_unpack('<BH4s',ack)}
 assert sorted(ack)==list(range(6))
 for j in range(6):
  lane,b=divmod(j,3)
  for w in [0,1]:
   n=0x301+w*256+16*lane+b;time=int(t[seq%64,lane][('w'if w else 'f')+str(b+1)])
   p=ack[j]if w else data[96+j*24:120+j*24]
   out.append(struct.pack('<BHBHB24s',lane+1,n,4 if w else 12,time,1,p))
 return sorted(out,key=lambda v:int.from_bytes(v[4:6],'little'))
def openlib(path):
 parse=ct.CDLL(str(path)).parse15
 parse.argtypes=[ct.c_uint,ct.c_uint,ct.c_char_p]+[ct.c_uint]*6+[ct.c_void_p]*2
 parse.restype=ct.c_uint
 def run(seq,data,clocks,expected=None):
  m=ct.c_uint();out=(ct.c_int32*36)()
  rc=parse(seq,seq if expected is None else expected,data,len(data),*clocks,ct.byref(m),out)
  if rc:assert not any(out)
  return rc,m.value,tuple(out)
 return run

