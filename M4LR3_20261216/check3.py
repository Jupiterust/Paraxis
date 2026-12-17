from body3 import *
q=reload('I_E0')
p=reload('S_E0')
out=[]
for key,v in q.items():
 if key.startswith('clip'):
  k,b,j=key.split('_')[1:];n=rads[int(j)]
  c=props(g.tx(v,np.linalg.inv(orient(int(b)))))[1:]
  offset=c[1]-mid(k)
  assert offset*(-1 if k[0]=='L' else 1)>0
  out.append(dict(name=key,offset=offset,n=c[0],t=c[2]))
 if key.startswith(('L','R','seat','clip','pin','washer','bay')):
  assert np.max(abs(props(v)-props(p[key])))<1e-6
out10('clip_centers.csv',out)
print('same frame external parts and clip signs',len(out))
# independent volume of one integral rail
y=np.unique([*stations]);land=sum(min(16,abs(j-i))for i,j in zip(y,y[1:]))+16+24
assert abs(land-151.8)<1e-6
V=land*102.8+(508-land)*72-16*2*np.pi*3.01**2*1.5
for b in angles:
 v=vol(q['rail'+str(b)]);print(b,land,V,v)
 assert abs(v-V)<1e-5

