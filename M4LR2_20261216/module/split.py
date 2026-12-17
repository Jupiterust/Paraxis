from trace import *
bnd=rows('bounds')
def boxes(b):return {r['id']:np.array([float(r[x])for x in ('n0','y0','t0','n1','y1','t1')]).reshape(2,3) for r in bnd if int(r['deg'])==b}
def tr(q,b):
 p=np.array(np.meshgrid(*q.T)).reshape(3,-1).T@rot(b).T
 return np.vstack((p.min(0),p.max(0)))
def sep(a,b):return np.max(np.maximum(a[0]-b[1],b[0]-a[1]))
def ears(b):
 return {(k,j,s):tr(np.array([[58,y-6,min(s*13.15,s*16.15)],[82.7,y+6,max(s*13.15,s*16.15)]]),b-j)for k,y in mids.items()for j in [110,170]for s in [-1,1]}
def wire(k,step):
 v=T[k];m=rot(-20)
 d,l=[(3,0),(0,45)][step]
 for x,y,z,r,h,t in [[26.6,-51.2,-5.8,9+l,2.9+d,11.6],[35,-50.9,-2,27+l,2.3+d,4]]:
  pts=np.array(np.meshgrid([x,x+r],[y,y+h],[z,z+t])).reshape(3,-1).T@m.T@v[:3,:3].T+v[:3,3]
  yield pts
r=[];c=[];w=[];ax=[]
for b in [110,170]:
 d=boxes(b);rail=d.pop('rail'+str(b));rail[1,0]=1e9
 for k,v in d.items():
  g=sep(rail,v)
  r.append(dict(b=b,k=k,gap=g))
  assert g>4.80 or (k.startswith('seat')and abs(g)<1e-5)
 for (k,j,s),v in ears(b).items():
  g=sep(rail,v);assert g>.14999
  c.append(dict(b=b,k=k,ear=j,s=s,gap=g))
 for k in T:
  for step in (0,1):
   for num,p in enumerate(wire(k,step)):
    p=p@rot(b).T;z=np.vstack((p.min(0),p.max(0)))
    for (tag,j,s),v in list(ears(b).items())+[((key,b,0),None)for key in mids]:
     if j!=b:continue
     if s==0:v=np.array([[58,mids[tag]-4,-16.15],[61,mids[tag]+4,16.15]])
     gap=sep(z,v)
     w.append(dict(motor=k,step=step,box=num,b=b,ear=tag,sign=s,gap=gap))
 for k,y in mids.items():
  for err in [0,.03,.05,.08,.1,.12]:
   ax.append(dict(b=b,k=k,taken=err,skew_deg=math.degrees(math.atan((.15-err)/(abs(y)+6))),withdraw_deg=math.degrees(math.atan((.15-err)/21.7))))
save('sweep',r);save('guide',c);save('wire',w);save('limits',ax)
print('beam to ear',min(x['gap']for x in c),'opposite',min(x['gap']for x in c if x['b']!=x['ear']))
print('wire',min(w,key=lambda q:q['gap']),sum(q['gap']<=0 for q in w))
print('critical',min(x['gap']for x in r if not x['k'].startswith('seat')))
d=boxes(0)
for s,sign in [('L',-1),('R',1)]:
 print('empty projection',s,min((sign*v[0 if sign>0 else 1,1],k)for k,v in d.items()if half(k)==s))
 print('ear projection',s,min(sign*y-6 for k,y in mids.items()if k[0]==s))
print('guide', sorted(mids.items(),key=lambda x:x[1]))


