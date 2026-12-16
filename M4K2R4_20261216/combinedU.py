from datum import *
import integrate
def run():
 ts={}
 for z in readcsv(k4/'mount_T.csv'):
  if z['scene']=='E0' and z['side']=='L':
   ts[z['m'],z['typ']]=np.array([[float(z['T%d%d'%(i,j)]) for j in range(4)] for i in range(3)])
 src=dict(zip([q['key']for q in readcsv('K05_parts.csv')],get('K05.step')))
 for k,p in zip(['BC2','BC3','BD2','BD3'],get('K05U_arms.step')):src[k]=p
 m=list(readmotor());m[0]=get('K05U_flange.step')[0];wire=get(k4/'fixed/WireEnvelope.step')[0]
 for n in '1234':
  src['M'+n+'_1']=g.tx(m[1],ts[n,'fixed'])
  for i,r in enumerate(get('direct.step')):
   src['F'+n+'_'+str(i)]=g.tx(r,ts[n,'fixed'])
 def writer(k,rows):
  if k.endswith('parts.csv'):
   for r in rows:
    if r['key'][0] in 'MF' and (r['key'][0]=='M' or r['key'].endswith('_0')):r.update(rho=2.7,grams=r['volume']*.0027)
  save5('DU_'+k,rows)
 integrate.save=writer;output(src,'K05DU')
 x=dict(zip(src,get('K05DU.step')))
 for n in '1234':
  for i in [0,2,3]:
   U=ts[n,'fixed'if i else 'output'].copy()

   x['M'+n+'_'+str(i)]=g.tx(m[i],U)
  x['W'+n]=g.tx(wire,ts[n,'fixed'])
 print(len(x),flush=True)
 pairs(x)
if __name__=='__main__':run()

