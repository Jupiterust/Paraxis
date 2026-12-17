from framesM import *
base0=scenes['II_L_080']
q0={s:ori(s) for s in 'LR'}
x0=ori('L')
def bar(x,z,c):
 x=U(x);y=U(np.cross(z,x));return xf(np.stack([x,y,np.cross(x,y)],axis=1),c)
def rod(t,n):
 d=t[n+'_rod'];x=d[:3,2]
 def proj(v):return U(v-(v@x)*x)
 return bar(x,proj(np.array([0.,0.,-1.]))+proj(t['footplate'][:3,1]),d[:3,3])
def axes(t,s):
 w=localM(t,s);a=q0[s];o=np.eye(4)
 r={i:o for i in nums}
 for i in (0,140,158):r[i]=bar(w['OD'][:3,3],[0,0,1],[0,0,0])@np.linalg.inv(x0[0])
 P=w['P'][:3,3]
 for i in [4]+list(range(126,139)):r[i]=bar(w['DP'][:3,3]-P,[0,0,1],P)@np.linalg.inv(x0[4])
 r[18]=w['footplate']@np.linalg.inv(x0[18])
 for i in [19,85,87,88,89]:r[i]=w['carrier']@np.linalg.inv(x0[19])
 for j in range(2):
  n='N'+str(j+1);k=31*j
  for i in range(20+k,26+k):r[i]=a[i]@np.linalg.inv(x0[i])
  for i in [26,37,38,39,40,47,48,49,50]:r[i+k]=rod(w,n)@np.linalg.inv(x0[26+k])
  c=w[n+'_crank'][:3,3];u=w[n+'_rod'][:3,3]
  for i in range(27,37):r[i+k]=bar(c-u,[0,0,np.sign(c[2])],u)@np.linalg.inv(x0[27+k])
  for i in range(41,47):r[i+k]=w['footplate']@np.linalg.inv(a[18])@a[i+k]@np.linalg.inv(x0[i+k])
 return r
def tr0(t):
 d={}
 for s in 'LR':
  raw=trans(t,s)
  for k in upper:
   if k[0]!=s:continue
   z=k[1:]
   if z.startswith('H'):z='B'+z[1:3]
   if z.startswith('S'):z='M'+z[1]+'_0'
   if z.endswith(('_cap','_pull','_tab','_sleeve','_washer','_clip')):z=z[0]+'_monobloc'
   if z in raw:d[k]=inv(t)@raw[z]
 return d
upper=[r['id']for r in readcsv(str(up)+'.csv')]
ini=tr0(ref)
def assemble(t):
 m=dict.fromkeys(upper,np.eye(4))
 m.update({k:T@np.linalg.inv(ini[k])for k,T in tr0(t).items()})
 for s in 'LR':
  H=inv(t)@cp(t,s)
  m.update({s+low(i):H@T for i,T in axes(t,s).items()})
 return m
if __name__=='__main__':
 for s in 'LR':
  errs={i:abs(T@x0[i]-q0[s][i]).max()for i,T in axes(base0,s).items() if i in x0}
  print(s,max(errs.values()),[i for i,e in errs.items()if e>1e-5])
 checks=[]
 for pose,t in scenes.items():
  for s in 'LR':
   w=localM(t,s);a=axes(t,s)
   for j in range(2):
    k=31*j;n='N'+str(j+1);T=a[26+k]@x0[26+k];v=(a[41+k]@x0[41+k])[:3,3];u=(a[27+k]@x0[27+k])[:3,3]
    checks.append(dict(scene=pose,side=s,n=n,U=np.linalg.norm(T[:3,3]-u),V=np.linalg.norm(v-T[:3,3]-315.706430880232*T[:3,0]),dp=np.linalg.norm(w['DP'][:3,3]-(a[4]@x0[4]@[418.5042041589329,0,0,1])[:3]),ortho=max(abs(T[:3,:3].T@T[:3,:3]-np.eye(3)).max()for T in assemble(t).values())))
 dump('joins',checks)
 print({k:max(float(z[k])for z in checks)for k in ['U','V','dp','ortho']})
 mats={k:assemble(t)for k,t in scenes.items()}
 Path('poses.json').write_text(json.dumps({k:dict(world=np.linalg.inv(inv(scenes[k])).tolist(),T={j:p.tolist()for j,p in m.items()})for k,m in mats.items()},separators=(',',':')))

