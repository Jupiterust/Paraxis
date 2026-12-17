from kit import *
folder=Path('E:/Paraxis/M4LR5_20261216')
def loadset(f,prefix=''):
 rs=readcsv(str(f)+'.csv')
 return {prefix+x['id']:(q,x) for x,q in zip(rs,get(str(f)+'.step'),strict=True)}
f=loadset(folder/'L05I_E0')
new={**loadset('lock/retain'),**loadset('tray/guide','bay_'),**loadset('hub/J6')}
rev=loadset('hub/J6R')
out=[]
for name,changes in [('L06M',dict(new,**rev)),('L06U',new)]:
 parts={**f,**changes}
 assert len(parts)==505
 tag=name+'_E0'
 save(tag,[q for q,x in parts.values()])
 data=[]
 for (k,(q,x)),solid in zip(parts.items(),get(tag+'.step'),strict=True):
  vol,*cen=precision(solid)
  delta=vol-float(x['V'])
  assert valid(solid)[:2]==(1,True) and abs(delta)<.001,(k,delta)
  item=k in changes
  row=dict(id=k,V=vol,delta=delta,x=cen[0],y=cen[1],z=cen[2],replacement=int(item),change_g=0)
  if item:
   if 'old_g' in x:
    old=float(f[k][1]['V'])*.00785 if k in f else 0
    assert abs(old-float(x['old_g']))<1e-6
   else:old=float(f[k][1]['g'] or 0)
   row['change_g']=float(x['g'])-old
  data.append(row)
 out10(tag+'.csv',data)
 print(name,len(data),sum(x['change_g']for x in data),max(abs(x['delta'])for x in data),flush=True)
 box={k:np.array(g.box(q)).reshape(2,3)for k,(q,x)in parts.items()}
 for i,j in combinations(parts,2):
  if not (i in changes or j in changes):continue
  if name=='L06U' and i not in rev and j not in rev:continue
  a,b=box[i],box[j]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-5:continue
  out.append(dict(tag=name,i=i,j=j,V=common6(parts[i][0],parts[j][0])))
 out10('assembly_pairs.csv',out)
 print(len(out),max(out,key=lambda r:r['V']),flush=True)
assert max(t['V']for t in out)<1e-6

