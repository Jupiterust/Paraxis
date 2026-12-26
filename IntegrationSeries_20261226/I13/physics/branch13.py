"""I13 offline. Use I12's sealed MuJoCo loader, I11 fixtures, only local D: caches."""
import os,sys,csv,hashlib,itertools,types
from pathlib import Path
if not __debug__:raise RuntimeError('keep assertions enabled')
sys.dont_write_bytecode=True
out=Path(__file__).resolve().parent
prior=Path(os.getenv('I12_HOME',out.parent.parent/'Integration12_20261226')).resolve()
phy=prior/'physics'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
manifest=prior/'SHA256.txt'
assert sha(manifest)=='fb924aaea0273731fee4c0374689983d729d4ee487808d82c103844e01625c63'
sources=[]
for line in manifest.read_text(encoding='utf-8-sig').splitlines():
 h,n=line.split('  ',1)
 if n.startswith('physics/') or n in ('electric/branches.csv','handoff.md'):
  assert sha(prior/n)==h
  sources.append(dict(origin='I12',path=n,sha256=h))
# Use this script's __file__ for output and cache routing. Nothing writes to the prior tree.
src=phy/'stop12.py';p=types.ModuleType('i12offline');p.__file__=str(out/'branch13.py')
exec(compile(src.read_text(encoding='utf-8-sig'),str(src),'exec'),p.__dict__)
np,mj,read,kernel,digest=p.np,p.mj,p.read,p.kernel,p.digest
assert p.OUT==out and len(p.inputs)==368
sources.extend(dict(origin='I11',path=a['relative'],sha256=a['sha256']) for a in p.inputs)
assert sha(Path(mj.__file__).with_name('mujoco.dll'))==read(phy/'engine.csv')[0]['mujoco_dll_sha']
boards='F1 F2 F3 R1 R2 R3'.split()
groups={'L':['R1'],'R':['R3'],'H':['F1','F2','F3','R2']}
assert set(groups['H'])=={r['branch'] for r in read(prior/'electric/branches.csv')}
seeds={r['case']:r for r in read(phy/'seeds.csv')}
interface=read(p.SRC/'source/fixture/interface.csv')
snapshots=p.arr(phy/'stop_states.npz')
def restore(case):
 s,m,*_=kernel.model(case[0])
 z={k.split('__')[1]:v for k,v in snapshots.items() if k.startswith(case+'__')}
 assert digest(*(z[k] for k in ('state','b','held','I','goal')))==seeds[case]['state_sha']
 rows=[r for r in interface if r['plan']==('Pair' if case[0]=='F' else 'U27')]
 assert [m.actuator(i).name for i in range(12)]==[a['axis'] for a in rows]
 assert np.array_equal(z['iv'],[int(a['iqvel']) for a in rows]) and np.array_equal(z['iq'],[int(a['iqpos']) for a in rows])
 assert np.array_equal(z['foot'],s.foot) and np.array_equal(z['iv'],s.iv)
 index=np.array([boards.index(r['board']) for r in rows])
 assert np.array_equal(np.bincount(index),[2]*6)
 assert {r['axis']:r['board']+r['physical'] for r in rows if r['board'] in ('R1','R3')}==dict(LN1='R1B',LN2='R1A',RN1='R3A',RN2='R3B')
 return m,z,index
def policies():
 for tag,loss in [('R1',['R1']),('R3',['R3']),('ankles',['R1','R3']),('hips',groups['H']),('all',boards),('hold',[])]+[(b,[b]) for b in groups['H']]:
  yield tag,[0 if b in loss else None for b in boards]
 for order in itertools.permutations('LRH'):
  for spacing in ([500,1000,2000,4000] if order in [('L','R','H'),('H','R','L')] else [2000]):
   byboard={board:i*spacing for i,g in enumerate(order) for board in groups[g]}
   yield ''.join(order)+'_'+str(spacing),[byboard[b] for b in boards]
 for t in (500,1000,2000,4000):
  yield 'all_'+str(t),[t]*6
def run_one(m,z,index,loss,us=50):
 dt=m.opt.timestep=us*1e-6
 d=mj.MjData(m);mj.mj_setState(m,d,z['state'],kernel.spec)
 assert np.array_equal(z['state'],kernel.state(m,d))
 J=np.empty((6,m.nv));flat=np.zeros(720);b=z['b'].copy()
 v=z['iv'];q=z['iq'];q0=d.qpos[q].copy();z0=d.qpos[2];tau=d.ctrl[:12].copy()
 assert not d.ctrl[12:].any() and not d.xfrc_applied.any() and not m.dof_damping[v].any()
 x=np.empty((250000//us,18));t0=d.time
 x[:,12:]=np.arange(len(x))[:,None]*us<np.array([t if t is not None else np.inf for t in loss])
 ck,skew,ct,shape,terrain,edge=map(float,[z[k] for k in ('ck','skew','ct','shape','terrain','edge')])
 for i,r in enumerate(x):
  mj.mj_step1(m,d);assert d.ncon==0
  d.qfrc_applied[:]=0
  for h,body in enumerate(z['foot']):
   mj.mj_jacBody(m,d,J[:3],J[3:],body);tw=J@d.qvel;pos=d.xpos[body];A=d.xmat[body]
   G=kernel.field(z['P'][h],pos,A,int(shape),terrain,edge) if h else flat
   w,gap,_,pk,*_=kernel.gridstep(z['P'][h],pos,A,tw,z['ka'][h],z['area'][h],b[h],dt,ck+skew*(2*h-1),ct,.55,0,G)
   d.qfrc_applied[:]+=J.T@w
   r[h*2:h*2+2]=w[2],pk;r[4+h]=gap*1000
  d.ctrl[:12]=tau*r[12:][index]
  r[6:12]=1000*(z0-d.qpos[2]),d.qvel[2],abs(d.qpos[q]-q0).max(),abs(d.qvel[v]).max(),abs(d.ctrl[:12]).max(),abs(d.efc_pos[:42]).max()*1000
  mj.mj_step2(m,d)
  if r[8]>.1:
   x=x[:i+1];break
 assert np.isfinite(x).all() and not sum(d.warning.number) and abs((d.time-t0)*1e6-len(x)*us)<.001
 return x,digest(x,kernel.state(m,d),b)
def stats(case,tag,us,loss,x,end):
 def first(mask):
  ids=np.flatnonzero(mask);return int(ids[0])*us if len(ids) else ''
 f=x[:,0]+x[:,2];mg=float(seeds[case]['weight_N']);gap=np.maximum(mg-f,0)
 pk=x[:,[1,3]];i,j=np.unravel_index(pk.argmax(),pk.shape)
 clear=(x[:,4]>0)&(x[:,5]>0)
 a=x.astype('<f4')
 r=dict(id=f'{case}_{tag}_{us}',case=case,mode=tag,dt_us=us,steps=len(x),stop_us=seeds[case]['stop_us'],last_us=(len(x)-1)*us,
  **{b+'_loss_us':t if t is not None else '' for b,t in zip(boards,loss)},
  weight_N=mg,first_half_us=first(f<.5*mg),min_sum_N=f.min(),min_sum_us=f.argmin()*us,
  max_deficit_N=gap.max(),deficit_Ns=gap.sum()*us*1e-6,deficit_50ms_Ns=gap[:50000//us].sum()*us*1e-6,
  first_zero_us=first(f==0),zero_total_us=(f==0).sum()*us,first_clear_us=first(clear),clear_total_us=clear.sum()*us,
  first_79_us=first(pk.max(axis=1)>=79),peak_kPa=pk[i,j],foot='LR'[j],peak_us=i*us,
  first_drop10_us=first(x[:,6]>=10),max_drop_mm=x[:,6].max(),first_dq01_us=first(x[:,8]>.1),max_dq_rad=x[:,8].max(),
  trace_sha=hashlib.sha256(a.tobytes()).hexdigest(),full_sha=digest(x),end_sha=end,evidence='PROXY',status='OPEN',valid=0,enable=0)
 return r,a
def batch():
 rows=[];traces={}
 p.emit('sources',sources)
 p.emit('mapping',[{k:r[k] for k in ('plan','axis','board','physical','logical','bus','iqpos','iqvel','measured','valid','enable')} for r in interface])
 with np.load(phy/'traces.npz') as ref:
  for case in seeds:
   m,z,index=restore(case)
   for tag,loss in policies():
    for us in ([50,5] if case in ('F_black','R_black') and tag in ('R1','LRH_2000') else [50]):
     x,end=run_one(m,z,index,loss,us)
     if tag in ('all','hold'):
      assert np.array_equal(x[:,:12],ref[case+('_zero_50' if tag=='all' else '_hold_50')])
     r,a=stats(case,tag,us,loss,x,end)
     traces[r['id']]=a;rows.append(r)
     print(r['id'],len(a),r['peak_kPa'],r['first_dq01_us'],flush=True)
 p.emit('summary',rows)
 f=out/'traces.npz'
 if '--write' in sys.argv:np.savez_compressed(f,**traces)
 with np.load(f) as saved:assert saved.files==list(traces) and all(np.array_equal(saved[k],a) for k,a in traces.items())
 print('OK',len(rows),sum(map(len,traces.values())),f.stat().st_size,flush=True)
if __name__=='__main__':batch()
