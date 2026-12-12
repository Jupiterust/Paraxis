from screen import *
KEYS={'W1':['d','p','q','psi','L','R'],'W2':['ds','R','e','ts','x','w'],'W3':['eta','delta','r_frac','length','R','w']};local={'W1':['d','p','q'],'W2':['R','ds','x'],'W3':['delta','r_frac','length']}
def ranges(typ):
 vals=dict(x=(-R0/2,R0/2),y=(-10,10),w=(10,40),d=(0,R0/2),L=(0,R0/2),p=(-.1,.1),q=(-.1,.1),psi=(-pi,pi),ds=(0,R0),e=(.125,.5),ts=(1,5),r_frac=(1/12,1/4),length=(10,40),eta=(0,1),delta=(pi/6,pi/2),R=(R0/4 if typ=='W2' else R0/2,R0));return vals
def derive(typ,g,k):
 if typ=='W2':return dict(dh_dvar=float(k in ['ds','R']),shell_width_dvar=2.*(k in ['R','ts']),method='sphere lowest point and shell derivatives from exact formula')
 if typ=='W1':
  def uder(x,dx):y=unit(x);return y,(dx-y*(y@dx))/np.linalg.norm(x)
  ax,da=uder(n+g['p']*t+g['q']*l,(k=='p')*t+(k=='q')*l);ff,df=uder(t-(t@ax)*ax,-(t@da)*ax-(t@ax)*da);ps=g['psi'];ff0=ff.copy();df0=df.copy();ff=cos(ps)*ff0+sin(ps)*np.cross(ax,ff0);df=cos(ps)*df0+sin(ps)*(np.cross(da,ff0)+np.cross(ax,df0))+(k=='psi')*(-sin(ps)*ff0+cos(ps)*np.cross(ax,ff0));axle=np.cross(ax,ff);dex=np.cross(da,ff)+np.cross(ax,df);s=np.sqrt(1-(axle@n)**2);dh=((k=='L')*ax+g['L']*da+(k=='d')*ff+g['d']*df)@n+(k=='R')*s-(g['R']-g['w']/2)*(axle@n)*(dex@n)/s;return dict(dh_dvar=dh,method='unit-vector projector, Rodrigues derivative and toroidal support derivative')
 # positive right support height Rgeom=max_j ((R-r)cos u + l/2 |hand sinδ sin u| + r sqrt(1-(sinδ sin u)^2)); active ties envelope gives directional derivative, at zero z include absolute cusp.
 vals=[]
 for jj in range(g['N']):
  u=2*pi*(jj+g['eta'])/g['N'];du=2*pi/g['N'] if k=='eta' else 0.;d=g['delta'];R=g['R'];r=R*g['r_frac'];dr=g['r_frac']*(k=='R')+R*(k=='r_frac');ez=g['hand']*sin(d)*sin(u);dez=g['hand']*(cos(d)*(k=='delta')*sin(u)+sin(d)*cos(u)*du);sr=np.sqrt(max(0,1-ez**2));length=g['length'];h=(R-r)*cos(u)+length/2*abs(ez)+r*sr
  if sr<1e-12:return dict(status='nondifferentiable cylinder axial tip')
  v=((k=='R')-dr)*cos(u)-(R-r)*sin(u)*du+(k=='length')*abs(ez)/2+dr*sr-r*ez*dez/sr;lo=hi=v+length/2*np.sign(ez)*dez
  if abs(ez)<1e-12:lo=v-length/2*abs(dez);hi=v+length/2*abs(dez)
  vals.append((h,lo,hi))
 top=max(x[0] for x in vals);take=[x for x in vals if top-x[0]<1e-8];return dict(support_height_one_sided_derivative=[min(x[1] for x in take),max(x[2] for x in take)],n_active=len(take),method='finite-cylinder support function derivative on all active branches')
def adjust(typ,g,key,frac,bounce=False):
 lo,hi=ranges(typ)[key];val=g[key]+frac*(hi-lo)
 if bounce and (val>hi or val<lo):val=g[key]-frac*(hi-lo)
 if val>hi+1e-12 or val<lo-1e-12:return None
 if key=='eta' and val>=1:return None
 return dict(g,**{key:val})
def getdb(st):
 db=snapshot(st);c=j(st,Path(db[0]['B_12证书与同任务见证.json']))['F0_D2_B02'];db[-1]['rho']=float(a(db[2]['metric_coeff']['b'])@a(c['nominal_witness_u']));return db
def runD():
 st='D';db=getdb(st);prev=j(st,P/'C_screen.json');out={}
 for typ,x in prev.items():
  p=x['leading'];ls=[];ss=[];results=[];out[typ]=dict(samples=ls,sensitivities=ss,checks=results)
  if p is None:continue
  for kk in KEYS[typ]:reserve(st,'analytic derivative '+kk,typ+' sensitivity',1,6);ss.append(dict(key=kk,**derive(typ,p['g'],kk)))
  for i,(kk,frac) in enumerate([(k,1/64) for k in KEYS[typ]]+[(KEYS[typ][0],1/32),(KEYS[typ][0],-1/32)]):
   gg=adjust(typ,p['g'],kk,frac,i<6)
   if gg is None:ls.append(dict(reason='outside domain',key=kk));continue
   r=pair(st,typ,i,gg,db,fixed_h=p['h'] if kk in ('eta','psi') else None);ls.append(r)
   if i>=6 and r['geom_ok']:results.append(dict(id=i,F=tangent(st,r,db,'F'),static=reaction(st,r,db)))
  save(st,P/'D_sensitivity.json',plain(out))
 print([(k,len(x['samples']),len(x['checks'])) for k,x in out.items()])

