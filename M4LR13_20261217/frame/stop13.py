from retain13 import *
p,z=pair()
rows=[]
for row in readcsv("stops.csv"):
 base,t,dy,stop=(float(row[i]) for i in ['z','t','offset','stop'])
 if t!=.88:continue
 for direction in [-1,1]:
  y=stop+direction*.005
  fork=g.tx(p,xf(np.eye(3),[0,-y,base-.29]))
  shoe=g.tx(z,xf(np.eye(3),[0,-dy,0]))
  hit=common6(fork,shoe)
  print(base,t,dy,stop,y,hit,flush=True)
  rows.append(dict(**row,y=y,hit=hit))
  assert (hit>1e-7)==(direction==1)
out10("stopTest.csv",rows)
