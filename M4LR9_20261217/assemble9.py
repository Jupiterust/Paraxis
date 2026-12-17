from kit import *
d=Path('E:/Paraxis/M4LR8_20261217')
def loadset(f,prefix=''):
 rs=readcsv(str(f)+'.csv')
 return {prefix+x['id']:(q,x) for x,q in zip(rs,get(str(f)+'.step'),strict=True)}
def parts9():
 f=loadset(d/'L08P_E0')
 new={**loadset('frame/retain'),**loadset('hub/J9')}
 old={r+x['id']:float(x['g']) for r,p in [('','frame/retain')]for x in readcsv(d/(p+'.csv'))}
 for k,(q,x) in new.items():
  if k in old:x['old_g']=old[k]
  elif k.endswith('thrust2'):assert k not in f and float(x['old_g'])==0
  else:assert abs(float(x['old_g'])-.00785*float(f[k][1]['V']))<1e-6
 for side in 'LR':
  for i in '2':
   k=side+'AC'+i;v=get('arm/LQC'+i+'.step')[0]
   if side=='R':v=g.tx(v,xf(np.eye(3),np.array([0.,250.,0.])))
   V=precision(v)[0]
   new[k]=(v,dict(V=V,old_g=.0027*float(f[k][1]['V']),g=V*.0027))
 assert new.keys()-f.keys()=={i+'_thrust2' for i in ('LC','LD','RC','RD')}
 return dict(f,**new),new
if __name__=='__main__':
 parts,changes=parts9()
 assert len(parts)==509
 tag='L09Q_E0'
 save(tag,[q for q,x in parts.values()])
 data=[]
 for (k,(q,x)),solid in zip(parts.items(),get(tag+'.step'),strict=True):
  vol,*cen=precision(solid);delta=vol-float(x['V'])
  assert valid(solid)[:2]==(1,True) and abs(delta)<.001,(k,delta)
  item=k in changes
  data.append(dict(id=k,V=vol,delta=delta,x=cen[0],y=cen[1],z=cen[2],replacement=int(item),change_g=float(x['g'])-float(x['old_g'])if item else 0))
 out10(tag+'.csv',data)
 print(len(changes),len(data),sum(x['change_g']for x in data),max(abs(x['delta'])for x in data),flush=True)
 box={k:np.array(g.box(q)).reshape(2,3)for k,(q,x)in parts.items()}
 out=[]
 for i,j in combinations(parts,2):
  if i not in changes and j not in changes:continue
  a,b=box[i],box[j]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-5:continue
  out.append(dict(i=i,j=j,V=common6(parts[i][0],parts[j][0])))
  if out[-1]['V']>1e-6:print(out[-1],flush=True)
 out10('assembly_pairs.csv',out)
 print(len(out),max(out,key=lambda r:r['V']),flush=True)
 assert max(t['V']for t in out)<1e-6

