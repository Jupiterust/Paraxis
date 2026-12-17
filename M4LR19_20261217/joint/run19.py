from joint19 import *
start=time.perf_counter()
options=[dict(level=1),dict(level=2),dict(level=2,kc=5e4),dict(level=2,kc=8e5),dict(level=2,trim=0),dict(level=2,outer=5.985),dict(level=2,gap=2),dict(level=2,gap=6),dict(level=3)]
with open("cases.csv","w",encoding="utf-8-sig",newline='')as f:
 writer=None
 for ix,params in enumerate(options):
  for j,bias in enumerate([0.,.6]):
   t='joint'+str(ix)+str(j)
   r=solve(**params,bias=bias,tag=t)
   a=dict(file=t+'.npz',time=time.perf_counter()-start,**r)
   if not writer:writer=csv.DictWriter(f,fieldnames=a.keys());writer.writeheader()
   writer.writerow(a);f.flush()
   print(a['time'],flush=True)
