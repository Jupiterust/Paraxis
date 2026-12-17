from kit import *
def write(d,tag):
 rows=[]
 save(tag,list(d.values()))
 for (k,s),r in zip(d.items(),get(tag+'.step'),strict=True):
  v,x,y,z=precision(r);delta=v-precision(s)[0];assert valid(r)[:2]==(1,True) and abs(delta)<.001
  rho=7.85 if k.startswith(('pin','key','shoe','bay_bolt')) else 2.7
  m=v*rho*.001 if k.startswith(('seat','pin','rail','sleeve','key','shoe','bay_')) and k not in ('bay_BAT','bay_PWR','bay_CPU','bay_trunk1','bay_trunk-1') else ''
  rows.append(dict(id=k,V=v,delta=delta,g=m,x=x,y=y,z=z))
 out10(tag+'.csv',rows)
 print(tag,len(rows),max(abs(q['delta'])for q in rows),sum(t['g']or 0 for t in rows),flush=True)
if __name__=='__main__':
 for which in ['','3']:
  tag='L05'+('V3' if which else 'I')
  f=base5(which);write(f,tag)
  if which:
   f.update(create());f.update(tray5());write(f,tag+'_E0')

