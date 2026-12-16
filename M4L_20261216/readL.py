from makeL import *
def verify(tag):
 arr=get('L01'+tag+'_E0.step')
 rows=[]
 for q,r in zip(arr,readcsv('assembly'+tag+'.csv'),strict=True):
  u=valid(q)[:2]
  rows.append(dict(id=r['id'],valid=int(u==(1,True)),delta=vol(q)-float(r['mm3'])))
 out10('validated'+tag+'.csv',rows)
 print(tag,len(rows),sum(v['valid']for v in rows),max(abs(v['delta']) for v in rows),flush=True)
if __name__=='__main__':
 f=get('L01B_frame.step')
 src=readcsv('assembly.csv')
 d={x['id']:v for x,v in zip(src[:10],f,strict=True)}
 z={**d,**create()}
 assert list(z)==[x['id']for x in src]
 out10('assemblyB.csv',[dict(id=k,mm3=vol(v))for k,v in z.items()])
 w=g.STEPControl_Writer();assert int(w.Transfer(g.compound(list(z.values())),g.STEPControl_AsIs))==1 and int(w.Write('L01B_E0.step'))==1
 verify('B');verify('')
