import csv
def rd(p):
 with open(p+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
z=rd('../summary7');data=[]
for tag in sorted(set(i['tag']for i in z)):
 v=max((i for i in z if i['tag']==tag),key=lambda i:float(i['T']))
 for r in rd('axial'):
  T=float(v['T'])
  data.append(dict(tag=tag,pose=v['pose'],flip=v['flip'],T=T,state=r['state'],mode=r['mode'],VM=T*float(r['vm_N']),P=T*float(r['strip_p_N'])))
with open('wing.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
