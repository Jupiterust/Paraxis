"""Generate blank timing requests, or replay a six-board timing set on the I12 entry."""
import os,sys,math,re,csv,hashlib
from pathlib import Path
path=Path(sys.argv[sys.argv.index('--input')+1]).resolve() if '--input' in sys.argv else None
import branch13 as b
np=b.np
def template():
 rows=[]
 for case,seed in b.seeds.items():
  plan='Pair' if case[0]=='F' else 'U27'
  for board in b.boards:
   axes={r['physical']:r['axis'] for r in b.interface if r['board']==board and r['plan']==plan}
   rows.append(dict(case=case,board=board,axis_A=axes['A'],axis_B=axes['B'],stop_us=seed['stop_us'],seed_sha=seed['state_sha'],
    action='',source_cut_us='',branch_current_end_us='',torque_loss_us='',uncertainty_us='',reference='',record_sha='',basis='',measured_support='',comment='',status='OPEN',valid=0,enable=0))
 return rows
def number(v):
 t=float(v)
 if not math.isfinite(t) or t<0:raise ValueError('finite nonnegative relative times required')
 return t
def validate(rows):
 if len(rows)!=6 or len({r['case'] for r in rows})!=1 or len({r['board'] for r in rows})!=6:raise ValueError('one case, six unique boards')
 case=rows[0]['case']
 expected={(r['case'],r['board']):r for r in template()}
 if set(r['board'] for r in rows)!=set(b.boards) or case not in b.seeds:raise ValueError('unknown board/case')
 result={}
 for r in rows:
  board=r['board'];identity=expected[case,board]
  for k in ('axis_A','axis_B','stop_us','seed_sha','status','valid','enable'):
   if str(identity[k])!=r[k]:raise ValueError('identity or authorization mismatch '+k)
  if r['basis'] not in ('PROXY','OBSERVED_UNVERIFIED'):raise ValueError('timing basis required')
  if r['basis']=='OBSERVED_UNVERIFIED':
   if not re.fullmatch('[a-fA-F0-9]{64}',r['record_sha']) or not r['reference'].strip():raise ValueError('reference and raw evidence hash required')
  for k in ('source_cut_us','branch_current_end_us'):
   if r[k]:number(r[k])
  if r['action']=='HOLD':
   if r['torque_loss_us'] or r['uncertainty_us'] or r['basis']!='PROXY':raise ValueError('hold is proxy only')
   result[board]=None
  elif r['action']=='LOSS':
   t=number(r['torque_loss_us']);u=number(r['uncertainty_us'])
   if t<u:raise ValueError('pre-entry interval would require an earlier state')
   result[board]=(t,u)
  else:raise ValueError('specify HOLD or LOSS')
 if all(v is None for v in result.values()):raise ValueError('no loss specified')
 return case,[result[k] for k in b.boards]
def apply(rows):
 case,plan=validate(rows)
 m,z,index=b.restore(case)
 lines=[];arrays={}
 for tag,s in [('early',-1),('center',0),('late',1)]:
  loss=[None if v is None else v[0]+s*v[1] for v in plan]
  x,end=b.run_one(m,z,index,loss,5)
  r,a=b.stats(case,tag,5,loss,x,end)
  r.update(input_sha=b.sha(path),external_labels=sum(row['basis']=='OBSERVED_UNVERIFIED' for row in rows))
  lines.append(r);arrays[tag]=a
 # Do not overwrite a previous refeed. Never emit into old package directories.
 folder=b.out/'refeed'
 if folder.exists():raise FileExistsError('use a fresh working copy without refeed')
 folder.mkdir()
 (folder/'input.csv').write_bytes(path.read_bytes())
 with (folder/'summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(lines[0]));w.writeheader();w.writerows(lines)
 np.savez_compressed(folder/'traces.npz',**{r['id']:arrays[r['mode']] for r in lines})
 print('PROXY OPEN',case,len(lines))
def tests():
 example=[{k:str(v) for k,v in r.items()} for r in template()[:6]]
 for r in example:
  r.update(action='HOLD',basis='PROXY')
 example[3].update(action='LOSS',torque_loss_us='0',uncertainty_us='0')
 case,loss=validate(example)
 assert case=='F_black' and loss==[None,None,None,(0,0),None,None]
 for k,v in [('axis_A','LN1'),('board','R3'),('stop_us','2'),('seed_sha',''),('valid','1'),('basis','OBSERVED_UNVERIFIED'),('uncertainty_us','1'),('torque_loss_us','NaN'),('source_cut_us','-1'),('branch_current_end_us','inf'),('action','')]:
  challenge=[r.copy() for r in example];challenge[3][k]=v
  try:validate(challenge)
  except ValueError:pass
  else:raise AssertionError(k)
 print('timing contract tests OK')
if __name__=='__main__':
 if path:apply(b.read(path))
 else:b.p.emit('timing',template());tests()
