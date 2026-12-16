from datum import *
o=[]
for v in readcsv('loads5.csv'):
 for seat,R,mid,l,h in [('front',float(v['frontR']),-3.5,-6.3,-4.5),('rear',float(v['rearR']),-21.5,-23.96,-18.7)]:
  # scalar one-sided pressure strip parallel to radial resultant
  offset=max(0,l-mid,mid-h)
  o.append(dict(i=v['i'],m=v['m'],share=v['share'],group=v['group'],seat=seat,R=R,span=h-l,avg=R/(55*(h-l)),ecc=mid-(l+h)/2,offset=offset,residual_Nmm=R*offset,midseat_Nmm=R*abs(mid-(l+h)/2)))
save5('bearing_seat.csv',o)
for q in ('front','rear'):
 for s in ('foot','challenge'):
  a=[v for v in o if v['seat']==q and v['group']==s]
  print(q,s,*[max(v[k]for v in a)for k in ['R','avg','offset','residual_Nmm','midseat_Nmm']])

