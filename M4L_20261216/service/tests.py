from base import *
B={'pcb':pcb,'wire':wire,'plate':plate,'heads':g.compound(parts[16:])}
M={k:mdl(x)for k,x in B.items()}
V={'ax3':probe(3),'rad45':probe(0,45,3),'ax7':probe(7),'plate5.5':g.tx(plate,shift(5.5))}
V.update({'t'+str(i):tool(i,8) for i in range(6)})
V.update({'u'+str(i):tool(i,20) for i in range(6)})
Q={k:mdl(x)for k,x in V.items()}
data=[];hits=[]
for name,v in T.items():
 op=dict(L1='L2',L2='L1',R1='R2',R2='R1',L3='R4',R4='L3').get(name)
 mates=[T[op]] if op else []
 for a,q in Q.items():
  n=[]
  for j,y in enumerate([v]+mates):
   for b,w in M.items():
    if not j and ((a.startswith('plate')and b!='pcb')or (not a.startswith('plate') and (b=='wire'and not a.startswith(('t','u')) or (b=='heads'and a.startswith(('t','u')))))):continue
    d=dist(q,v,w,y)
    n.append(dict(name=name,target=op if j else name,a=a,b=b,mesh=d))
  data.append(min(n,key=lambda x:x['mesh']))
 if not op:continue
 t=np.linalg.inv(v)@T[op]
 for a,x,b in [('ax25',probe(25),'pcb'),('plate25',g.tx(plate,shift(25)),'heads' if name[1] in '12' else 'rear')]+[('tool'+str(i),tool(i),'plate')for i in range(6)]:
  c=common6(x,g.tx(B[b] if b in B else parts[14],t))
  hits.append(dict(name=name,op=op,a=a,b=b,vol=c))
 print(name,hits[-8:],flush=True)
write('probes',data);write('hits',hits)
print('min hit',min(x['vol'] for x in hits))
