from statics import *
def run(st):
 db=snapshot(st);b=j(st,Path(db[0]['B_12证书与同任务见证.json']))['F0_D2_B02'];db[-1]['rho']=float(a(db[2]['metric_coeff']['b'])@a(b['nominal_witness_u']));results={}
 for typ in ('W1','W2','W3'):
  rg=([0]+list(range(33,44))) if st=='C' else list(range(32));ls=[]
  for i in rg:ls.append(pair(st,typ,i,gen(typ,i),db))
  save(st,P/f'{st}_{typ}_geometry.json',ls); candidates=sched(ls,2 if st=='C' else 5);res=[]
  for r in candidates:
   t=tangent(st,r,db,'F');ss=reaction(st,r,db);res.append(dict(id=r['id'],F=t,static=ss));save(st,P/f'{st}_{typ}_{r["id"]}_检查.json',res[-1])
  seen=sorted([x for x in res if x['F']['status']==0],key=lambda x:x['F']['metrics']['k']);lr=next((r for r in candidates if seen and r['id']==seen[0]['id']),None)
  extra={}
  if lr is not None:
   extra['Z']=tangent(st,lr,db,'Z')
   if st=='E':
    extra['Ymax']=tangent(st,lr,db,'Ymax');extra['Ymin']=tangent(st,lr,db,'Ymin')
  pos=[x for x in res if x['static']['status']==0];neg=[x for x in res if x['static']['status']!=0]
  if st=='C' and pos:
   matches=[x for x in pos if lr and x['id']==lr['id']];pos=matches
  for x in pos[:1 if st=='C' else 2]:
   r=next(r for r in candidates if r['id']==x['id']);extra['ipm_'+str(r['id'])]=reaction(st,r,db,ind=True)
  if (st=='E' or not pos) and neg:
   x=neg[0];r=next(r for r in candidates if r['id']==x['id']);extra['outer_'+str(r['id'])]=reaction(st,r,db,outer=True)
  results[typ]=dict(eligible=sum(x['geom_ok'] for x in ls),selected=[x['id'] for x in candidates],leading=lr,points=res,supplements=extra);save(st,P/f'{st}_screen.json',results);print(typ,len(ls),results[typ]['eligible'],[(x['id'],x['F']['status'],x['static']['status']) for x in res],flush=True)
if __name__=='__main__':run(sys.argv[1])

