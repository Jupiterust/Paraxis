from five import *
def reload5():
 a=build4()
 for n in '1234':
  a.pop('R'+n);k='M'+n+'_0';a[k]=g.tx(a[k],xf(np.eye(3),[0,1,0]))
 o,R,_=frame(ref,'L');T=transforms(ref,'L',a)
 for line,b in zip(readcsv('K05_parts.csv'),get('K05.step')):
  k=line['key'];a[k]=g.tx(b,np.linalg.inv(T[k])@xf(R,o))
 return a

