"""A1 per-axis step-loss replay. No communication or hardware output."""
import branch13 as b
import sys,inspect,hashlib,csv
np=b.np
old=inspect.getsource(b.run_one)
new=old.replace('250000//us,18','250000//us,24').replace('r[12:][index]','r[12:]')
assert new.count('250000//us,24')==1 and '[index]'not in new
ctx=vars(b).copy()
exec(compile(new,'split_method','exec'),ctx)
def replay(case,loss,dt):
 m,z,idx=b.restore(case)
 ids=[m.actuator(i).name for i in range(12)]
 assert set(ids)==set(loss)
 x,end=ctx['run_one'](m,z,idx,[loss[n]for n in ids],dt)
 row,a=b.stats(case,'axis',dt,[None]*6,x,end)
 for k in b.boards:del row[k+'_loss_us']
 row.update({n+'_loss_us':loss[n]if loss[n]!=None else ''for n in ids})
 return row,a
def offline():
 lines=[];curves={}
 with np.load(b.out/'traces.npz')as ref:
  for case in b.seeds:
   ids=[r['axis']for r in b.interface if r['plan']==('Pair' if case[0]=='F' else 'U27')]
   for mode in ['LN1','LN2','RN1','RN2','R1_check']:
    loss={n:(0 if n==mode or (mode=='R1_check' and n.startswith('LN')) else None) for n in ids}
    row,a=replay(case,loss,50)
    if mode=='R1_check':assert np.array_equal(a[:,:12],ref[case+'_R1_50'][:,:12])
    row.update(id=case+'_'+mode+'_50',mode=mode);curves[row['id']]=a;lines.append(row)
 for mode in ['LN1','LN2','RN1','RN2']:
  case=max([x for x in lines if x['mode']==mode],key=lambda x:x['peak_kPa'])['case']
  row,a=replay(case,{n:0 if n==mode else None for n in ids},5)
  row.update(id=case+'_'+mode+'_5',mode=mode);curves[row['id']]=a;lines.append(row)
  print(row['id'],row['peak_kPa'],flush=True)
 b.p.emit('split',lines)
 path=b.out/'split.npz'
 if '--write'in sys.argv:np.savez_compressed(path,**curves)
 with np.load(path)as saved:assert list(curves)==saved.files and all(np.array_equal(a,saved[k])for k,a in curves.items())
 print(len(lines),sum(x['steps']for x in lines))
if __name__=='__main__':offline()
