from prep11 import *
def parts8():return get("head/Head11.step")[:14]
from itertools import combinations
arms=['BC2','BC3','BD2','BD3']
def local6():
 a=dict(zip([r['key'] for r in readcsv(k9/'K09_parts.csv')],get(k9/'K09.step'),strict=True))
 a={k:g.tx(v,np.linalg.inv(I6@at6(ref,'L',k)))for k,v in a.items()}
 plate=get('head/Head11.step')[15]
 for j in '1234':a['F'+j+'_0']=plate
 m=readmotor()
 for n in '1234':
  a['M'+n+'_0']=get(k8/'K08_key.step')[0]
  for i in [2,3]:a['M'+n+'_'+str(i)]=m[i]
  a['W'+n]=get(k4/'fixed/WireEnvelope.step')[0]
 return a
def view6():
 a=local6()
 for n in '1234':a['R'+n]=g.compound([a.pop('F'+n+'_'+str(i)) for i in range(7)])
 return a
