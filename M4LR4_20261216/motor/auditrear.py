from pocket import *
a=local[14]
for side in 'LR':
 for k,T in poses(ref,side,['M1_1','M2_1','M3_1','M4_1']).items():
  assert abs(T-A[side+k[1]]).max()<1e-8
print('8 placements equal')
for n in ['stock','P3','P4']:
 p=get(n+'.step')[0];z=get('mesh'+n+'.step')[0]
 assert valid(p)[:2]==(1,True) and valid(z)[:2]==(1,True)
 assert abs(props(p)-props(z)).max()<1e-5
 print(n,props(p),props(p)-props(z))
 if n=='stock':continue
 d,w=(3,2) if n=='P3'else (4,2.25)
 out=[]
 for deg in range(15,345,30):
  q=pocket(deg,d,w)
  D=[]
  for ax,R,r in [(0,53,3.44),(30,50,1.25),(0,42,1.25)]:
   for k in range(ax,360,60):
    ang=math.radians(k-deg)
    dist=math.hypot(max(53-d-R*math.cos(ang),0),max(abs(R*math.sin(ang))-4-w,0))-r
    D.append(dist)
  out.append(dict(deg=deg,hole_lower=min(D),cavity_lower=53-d-47,face=4-w,body=common6(q,p)))
 out10('land'+n+'.csv',out)
 print('Land min',min(r['hole_lower']for r in out),'Cut overlap',max(r['body']for r in out))
 assert min(r['hole_lower'] for r in out)>1 and max(r['body']for r in out)<1e-5
 dm=props(a)[0]-props(p)[0]
 rows=readcsv('map'+n+'.csv');print('g',dm*8,'Qremoved',sum(np.array([float(r[k])for k in 'xyz'])*dm for r in rows))

