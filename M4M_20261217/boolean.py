from scan import *
f=data()
m=poses();u={};cache={}
for row in readcsv('near.csv'):
 if float(row['mesh_mm'])<.17 or row['interface']=='mixed' and float(row['aabb'])<=.005:u.setdefault(int(row['uid']),row)
print(len(u),flush=True)
def pair(row):
 a,b,s=[row[k] for k in ('a','b','scene')]
 def view(k):
  if (s,k) not in cache:cache[s,k]=g.tx(f[native(k)],m[s][k])
  return cache[s,k]
 try:return common6(view(a),view(b))
 except Exception as e:return 'failed '+str(e)
with open('booleans.csv','w',encoding='utf-8-sig',newline='')as w:
 out=csv.writer(w);out.writerow('uid scene a b common_mm3'.split())
 for i,(uid,r) in enumerate(sorted(u.items(),key=lambda v:v[1]['interface']!='mixed')):
  volume=pair(r)
  out.writerow([uid,r['scene'],r['a'],r['b'],volume])
  if i%50==0:w.flush()
  if i%500==0:print(i,flush=True)

