from stress10 import *
rows=[]
for model,folder in [('QC2',prev/'arm'),('RC2',Path('.'))]:
 q=np.load(folder/('fine'+model+'_2.4.npz'))
 C,M,V=[q[k]for k in ('C','M','V')]
 for zone,center,radius in [('eye',(81.55,14.4),2.5),('shoulder',(82.5,24),3),('fork',(57.5564,67.6906),5),('heel',(91.5,17),3),('inside',(69.5,24),3)]:
  # Locate fork R4 arc by measured cylinder centre.
  if zone=='fork':center=(53.773717778292,65.255754466206);radius=6.
  sel=np.linalg.norm(C[:,:2]-center,axis=1)<radius
  m=M[sel];v=V[sel];p=C[sel]
  assert len(p)>10
  for tag in ['QN','QS','RN','RS','RF','RE','edge41']:
   f=np.load('../'+tag+'.npz')
   pair=np.concatenate([f['w'][i] for i in (0,4)],axis=1)
   a,b,c,d,e,g=(m@pair).transpose(1,0,2)
   y=np.sqrt(.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*(d*d+e*e+g*g))
   peakrow,col=np.unravel_index(y.argmax(),y.shape)
   s=y[:,col];order=np.argsort(s)
   def quantile(t):
    i=np.searchsorted(np.cumsum(v[order]),t*sum(v))
    return s[order[i]]
   rows.append(dict(model=model,zone=zone,tag=tag,n=len(v),V=sum(v),peak=max(s),q95=quantile(.95),q99=quantile(.99),v90=v[s>=90].sum(),v100=v[s>=100].sum(),motor='R1'if col>=104 else 'L1',ix=f['ix'][col%104],mirror=f['flip'][col%104],x=p[peakrow,0],y=p[peakrow,1],z=p[peakrow,2]))
tbl('patch.csv',rows)
for r in rows:
 if r['tag']=='RS':print(r['model'],r['zone'],r['n'],*[round(float(r[k]),3)for k in ['peak','q95','q99','v90','v100','x','y','z']])
