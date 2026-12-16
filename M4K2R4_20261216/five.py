from datum import *
from cad4 import *
from arms.belt4 import sleeve
def screw5():
 return {str(i):g.union(bolt(2,p,.5,7),bolt(3.75,p,7,9.2)) for i,p in enumerate(boltgroup())}
def bump(j):
 t=[(19.25,56,62,24),(20.5,56,65,23),(22.5,56,64.9,21)] if j=='C' else [(19.25,69,75,21),(20.5,66.85,75,18.5),(22.5,67,75,18)]
 return g.tx(sleeve(t),flat(j))
def build5():
 a=build4();pl=get(d5/'plate/plate5.step')[0]
 row=[]
 for j in 'CD':
  for i in (2,3):
   n=str(mnum(j,i));key='B'+j+str(i);k='M'+n+'_0'
   a.pop('R'+n);a['M'+n+'_1']=pl
   a[k]=g.tx(a[k],xf(np.eye(3),[0,1,0]))
   T=seat(j,i);old=a[key]
   inter=g.BRepAlgoAPI_Common(old,g.tx(a[k],T));assert inter.IsDone()
   new=g.cut(old,g.tx(bolt(23.1,[0,0,0],-.7,.5),T))
   a[key]=g.union(new,bump(j))
   assert valid(a[key])[:2]==(1,True)
   row.append(dict(key=key,old_invasion=vol(inter.Shape()),before=vol(old),after_cut=vol(new),final=vol(a[key])))
   for q,v in screw5().items():a['S'+n+q]=v
 save5('transition.csv',row);return a
if __name__=='__main__':
 a=world4(ref,'L',build5())
 def writer(n,r):
  if n.endswith('_parts.csv'):
   for v in r:
    if v['key'][0]=='M':v.update(rho=2.7,grams=v['volume']*.0027)
  save5(n,r)
 integrate.save=writer
 keys=[k for k in a if k[0]!='W' and (k[0]!='M' or k.endswith('_1'))]
 output({k:a[k] for k in keys},'K05')
 a.update(dict(zip(keys,get('K05.step'))))
 pairs(a)

