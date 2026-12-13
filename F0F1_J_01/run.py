from pathlib import Path
import sys,time,os,hashlib,json,traceback
start=time.perf_counter_ns()
base=Path(__file__).resolve().parent;root=base.parent
sys.path.insert(0,str(base))
assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def read(p):return json.loads(p.read_bytes())
def enc(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode()
spec=read(base/'scope.json')
def check():
 assert sha(base/'scope.json')==sys.argv[1]
 for rel,h in spec['files'].items():assert sha(root/rel)==h,rel
check()
out=base/'result';out.mkdir()
head='0'*64
def log(event,**kw):
 global head
 b=enc(dict(event=event,prev=head,elapsed_ns=time.perf_counter_ns()-start,**kw))+b'\n'
 with (out/'events.jsonl').open('ab') as f:f.write(b);f.flush();os.fsync(f.fileno())
 head=hashlib.sha256(b).hexdigest()
def keyed(n):return {r['key']:r for r in map(json.loads,(base/n).read_bytes().splitlines()) if 'key' in r}
def put(n,x):
 with (out/n).open('xb') as f:f.write(enc(x));f.flush();os.fsync(f.fileno())
 assert read(out/n)==x
 return sha(out/n)
log('start',pin=sys.argv[1])
try:
 import vector as vec, wrench, forces, mass,numpy as np
 from vector import exact,A,fibre
 from fractions import Fraction as Q
 from wrench import pair
 from contact import high
 def rat(r):return exact(r['rational'])
 def span(x):return A(x[0]).union(A(x[1]))
 def err(x):return A(0,high(x)) if x!=0 else A(0)
 exacts=keyed('forces_exact.jsonl');guards=keyed('forces_guard.jsonl')
 end={};records={};stages=[]
 assert set(exacts)==set(guards)==set(forces.KEYS)
 for key in forces.KEYS:
  log('endpoint',key=key)
  r=exacts[key];g=guards[key]
  assert all(t['all_within_1e_7'] for t in g['work'])
  assert all(g['ideal'][k] for k in ('physical_nonpositive','contact_work_within_tol','right_physical'))
  assert g['abs_sum']['interval'][1]<151
  row=fibre(int(key!='F0'))
  ws=[]
  for i in [0,1]:
   w=[rat(a)+err(rat(b)) for a,b in zip(r[['left','right'][i]],g['wrench_guard'][i],strict=True)]
   ws.append(w)
  # Physical check at fixed reference reserve. Original capacity variable checked below.
  v=wrench.evaluate(row,ws[1][:3],ws[1][3:],left_force=ws[0][:3],left_moment_world=ws[0][3:])
  residual=[span(x) for x in v['ground_residual']]
  c=np.array([span(x)/15 for x in v['first_kgm']],object)
  shift=residual[3:]-mass.cross(c,np.array(residual[:3],object))
  guardF=max(high(abs(x)+A('1e-11')) for x in residual[:3])
  guardM=max(high(abs(x)+A('2e-9')) for x in [*residual[3:],*shift])
  assert guardF<1e-5 and guardM<1e-6
  tr=rat(r['t']) if key!='F0' else A('.000001')
  if key!='F0':
   m=forces.MAN['keys'][key];e=read(forces.source(m['vector']))[m['guard']]
   tr+=err(A(e[-1]))
  assert tr>=A(float(2e-7)) and tr<=1
  work=[]
  for i,l in enumerate(v['legs']):
   for axis,ab in enumerate(l['tau_Nm']):
    cap=A('11.16') if axis<4 else A(10)
    # 2e-11*151+2e-9 plus evaluation/capacity guard rounded up.
    val=abs(span(ab))+cap*tr-cap+A('6e-9')
    work.append(high(val))
  if key in ('C-Z','D-Z'):
   F,t=forces.load(key)
   points=[[exact(a) for a in forces.xyz(key,j)] for j in range(720)]
   coeff,bias=wrench.lm2(row,points)
   v0=-(bias+sum(coeff[j,k]*exact(F[j][k]) for j in range(720) for k in range(3)))
   band=sum(abs(coeff[j,k])*A(e[3*j+k]) for j in range(720) for k in range(3))
   assert v0>0 and v0.overlaps(span(v['legs'][0]['tau_Nm'][1]))
   work[1]=high(v0+band+A('11.16')*(tr-1)+A('6e-9'))
   v['row11541']=dict(nominal=pair(v0+A('11.16')*(tr-1)),band=high(band),upper=work[1])
  assert max(work)<1e-7,(key,work)
  v.update(t_reference_only=v.pop('t'),actual_t=pair(tr),actual_work_excess_Nm=work,
           force_bound_N=guardF,moment_bound_Nm=guardM,right_normal=g['ideal']['totals'][1])
  end[key]=v
  records[key]=put(key+'.json',v)
  log('endpoint_pass',key=key,digest=records[key])
 # Structural proof that the same P domain admits the old Z as well.
 for c in 'CD':
  def matrix(q):return np.load(forces.source(forces.MAN['keys'][c+'-'+q]['matrix']),allow_pickle=False)
  with matrix('Z') as z,matrix('P') as p:
   for k in ('ub_rows','ub_columns','ub_values','u'):assert np.array_equal(p[k][:len(z[k])],z[k])
   for k in ('world','local','eq','b','area','side'):assert np.array_equal(p[k],z[k])
   assert np.all(p['lower']<=z['lower']) and np.all(p['upper']>=z['upper'])
   ix=p['ub_rows'][-2]
   assert np.array_equal(p['ub_columns'][ix:],np.arange(2162,4320,3)) and np.all(p['ub_values'][ix:]==1) and p['u'][-1]==.99999998
 log('domain_pass')
 transitions={}
 for c in 'CD':
  bounds=[]
  for z0,p0 in zip(end[c+'-Z']['legs'][1]['rod_load_N'],end[c+'-P']['legs'][1]['rod_load_N']):
   a,b=span(z0),span(p0)
   assert a<0 and b>0
   bounds.append(pair(-a/(b-a)))
  transitions[c]=bounds
 zero=mass.balls([0,0,0])
 cover=read(root/'F0F1_G2_01/result/cover.json')['leaves']
 for n,(a,b,f,h) in enumerate(cover):
  log('moving',leaf=n)
  row=read(root/'F0F1_G2_01/result'/f)
  v=wrench.evaluate(row,zero,zero)
  stages.append([a,b,f,put(f,v)])
 for i in (0,1):
  log('seam',i=i)
  v=wrench.evaluate(fibre(i),zero,zero)
  records['S'+str(i)]=put('S'+str(i)+'.json',v)
 check()
 book=put('certificate.json',dict(scope=sys.argv[1],same_pose=records,moving=stages,right_rod_crossings=transitions,
  route=['F0 to S0 at F0','S(s) on G2','S1 to respective Z at F1','respective Z to P at F1'],work_t='F0 and S 1e-6; original Z and P; affine at fixed poses'))
 log('seal',certificate=book)
 print(book,head)
except BaseException:
 log('failure',description=traceback.format_exc())
 raise
