from vary import *
def baseline(st,typ,db):
 prev=j(st,P/'E_screen.json')[typ];ls=j(st,P/('E_'+typ+'_geometry.json')); passed=[x for x in prev['points'] if x['static']['status']==0 and x['F']['status']==0]; 
 if not passed:return None
 best=min(x['F']['objective'] for x in passed);c=next(x for x in passed if x['F']['objective']<=best+1e-6)
 return next(r for r in ls if c['id']==r['id'])
def runF():
 db=getdb('F');out={}
 for typ in ('W1','W2','W3'):
  seed=baseline('F',typ,db);sample=[];res=[];out[typ]=dict(seed=seed,samples=sample,checks=res)
  if not seed:continue
  for batch,step in enumerate([1/8,1/16]):
   active=[]
   for i,(k,sign) in enumerate([(k,s) for k in local[typ] for s in (1,-1)]):
    gg=adjust(typ,seed['g'],k,sign*step);idx=batch*6+i
    if gg is None:sample.append(dict(id=idx,status='outside design box'));continue
    r=pair('F',typ,idx,gg,db);sample.append(r);active.append(r)
   for r in sched(active,2):res.append(dict(batch=batch,id=r['id'],F=tangent('F',r,db,'F'),static=reaction('F',r,db)))
   # Validated winner requires strict uncertainty bounds on LP and candidate geometric parameters. Prior numerical-only optima supply none.
  save('F',P/'F_local.json',out)
 print([(k,x['seed']['id'] if x['seed'] else None,len(x['checks'])) for k,x in out.items()])
def runG():
 db=getdb('G');out={};cards=db[5];configs=sorted(set(k['配置'] for k in cards)-{'Q1_K012','Wheel_450'},key=lambda nm:(min(float(k['相对该杆最小实测净距mm']) for k in cards if k['配置']==nm),nm))[:3]
 for typ in ('W1','W2','W3'):
  seed=baseline('G',typ,db);sample=[];res={};out[typ]=dict(E_seed=seed,samples=sample,checks=res,extra_config_names=configs)
  if not seed:continue
  g=seed['g'];h=seed['h']
  for i,c in enumerate(['Q1_K012','Wheel_450']):
   r=pair('G',typ,i,g,db,c,h);sample.append(r)
   if r['geom_ok']:
    if not i:res['F']=tangent('G',r,db,'F');res['F_ind']=tangent('G',r,db,'F',True)
    for ind in (False,True):
     nr=reaction('G',r,db,ind=ind);res[c+('_IPM' if ind else '_DS')]=nr
   save('G',P/'G_endpoint.json',out)
  for sg in (-1,1):
   gg=dict(g)
   if typ=='W1':gg['psi']=(gg['psi']+sg*2*pi/64+pi)%(2*pi)-pi
   elif typ=='W2':gg['R']+=sg*R0/128
   else:gg['eta']=(gg['eta']+sg/64)%1
   if typ=='W2' and gg['R']<R0/4:sample.append(dict(status='tolerance variation below design lower bound; preserved h, classified separately'))
   r=pair('G',typ,'phase'+str(sg),gg,db,fixed_h=h);sample.append(r)
   if r['geom_ok']:res['F_phase'+str(sg)]=tangent('G',r,db,'F')
  for sg in (-1,1):sample.append(pair('G',typ,'h'+str(sg),g,db,fixed_h=h+sg*R0/128))
  for c in configs:sample.append(pair('G',typ,'overlay_'+c,g,db,c,h))
  save('G',P/'G_endpoint.json',out)
  print(typ,[(r.get('config'),r.get('geom_ok')) for r in sample],[(k,v.get('status')) for k,v in res.items()],flush=True)

