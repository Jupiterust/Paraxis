from coarse import *
v=np.vstack([mot[1],mot[2]])
ar=json.loads((P/'meshE.json').read_bytes())
mod=fmodel(v)
for i in (1,2,3,4):
 a=[]
 for n,t in scenes.items():
  for side in 'LR':
   for k in ['G2_L2','G2_L3','L2','L3']:
    T=np.linalg.inv(ms(t,side,i))@piece(t,side,k)
    pnts=xyz(T,np.array(ar[k]).reshape(-1,3))
    if pnts[:,1].min()<8 and pnts[:,1].max()>-48 and min(np.linalg.norm(pnts[:,[0,2]],axis=1))<67:a.append((n,side,k,obj(fmodel(ar[k]),T)))
 print(i,len(a))
 out=[]
 for deg in range(0,360,5):
  m=obj(mod,xf(rx(0)))
  co,si=np.cos(np.radians(deg)),np.sin(np.radians(deg))
  m=obj(mod,xf(np.array([[co,0,-si],[0,1,0],[si,0,co]])))
  dist=min([(gap(b,m)[0],n,side,k)for n,side,k,b in a],default=(9,'','',''))
  out.append(dict(i=i,deg=deg,d=dist[0],n=dist[1],side=dist[2],k=dist[3]))
 save('phase%d.csv'%i,out)
 print(i,sorted(out,key=lambda x:-x['d'])[:2],flush=True)
