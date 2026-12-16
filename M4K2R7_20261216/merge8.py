from common8 import *
from itertools import combinations
arms=['BC2','BC3','BD2','BD3']
def local6():
 a=dict(zip([r['key'] for r in readcsv('K08_parts.csv')],get('K08.step'),strict=True))
 a={k:g.tx(v,np.linalg.inv(I6@at6(ref,'L',k)))for k,v in a.items()}
 m=readmotor()
 for n in '1234':
  a['M'+n+'_0']=get('K08_key.step')[0]
  for i in [2,3]:a['M'+n+'_'+str(i)]=m[i]
  a['W'+n]=get(k4/'fixed/WireEnvelope.step')[0]
 return a
def view6():
 a=local6()
 for n in '1234':a['R'+n]=g.compound([a.pop('F'+n+'_'+str(i)) for i in range(7)])
 return a
if __name__=='__main__':
 b=base8();b.update(dict(zip(arms,get('K08_arms.step'),strict=True)))
 for n in '1234':
  k='M'+n+'_1'
  b[k]=g.tx(get('plate8.step')[0],I6@at6(ref,'L',k))
 rows=readcsv(old/'DU_K05DU_parts.csv')
 for r in rows:r.update(volume=vol(b[r['key']]),grams=vol(b[r['key']])*float(r['rho'])*.001)
 save8('K08_parts.csv',rows)
 a=dict(zip(b,savepart(g.compound(list(b.values())),'K08.step'),strict=True))
 delta=[dict(key=k,mm3=vol(a[k])-vol(v))for k,v in b.items()]
 save8('stepdelta.csv',delta);print('volume',sum(x['mm3']for x in delta),max(abs(x['mm3'])for x in delta),'grams',sum(x['grams']for x in rows),flush=True)
 assert max(abs(x['mm3'])for x in delta)<.01 and abs(sum(x['mm3']for x in delta))<.01
 for k,v in local6().items():
  if k not in a:a[k]=g.tx(v,I6@at6(ref,'L',k))
 integrate.save=save8
 print('solids',len(a),flush=True)
 pairs(a)

