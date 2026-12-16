from merge7 import *
if __name__=='__main__':
 a=dict(zip([r['key'] for r in readcsv('K07_parts.csv')],get('K07.step'),strict=True))
 ss=get('light/P7W.step');assert len(ss)==20
 for n in '1234':
  T=I6@at6(ref,'L','M'+n+'_2')
  for ix,x in enumerate(ss):a['X'+n+'_'+str(ix)]=g.tx(x,T)
 fl=get(old/'K05U_flange.step')[0]
 for n in '1234':a['M'+n+'_0']=g.tx(fl,I6@at6(ref,'L','M'+n+'_0'))
 out='K07W.step'
 w=g.STEPControl_Writer();assert int(w.Transfer(g.compound(list(a.values())),g.STEPControl_AsIs))==1 and int(w.Write(out))==1
 r=dict(zip(a,get(out),strict=True))
 rows=[]
 for k,v in r.items():
  assert valid(v)[:2]==(1,True),k
  rows.append(dict(k=k,V=vol(v),delta=vol(v)-vol(a[k])))
 save7('Fvolume.csv',rows);print(len(r),max(rows,key=lambda x:abs(x['delta'])),sum(x['delta']for x in rows),flush=True)
 for k,v in local6().items():
  if k not in r and not k.endswith('_2') or k.startswith('W'):r[k]=g.tx(v,I6@at6(ref,'L',k))
 print(len(r),flush=True)
 integrate.save=lambda n,q:save7('F'+n,q)
 pairs(r)

