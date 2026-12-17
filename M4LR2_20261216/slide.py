from solver import *
a=rd('module/bounds');mov=[];stats=[]
for side in 'LR':
 sign=1 if side=='R' else -1
 # remove the 16 sleeves of target side as well. assume no bay installed.
 half=[i for i in a if i['deg']=='0' and i['id'].startswith(side)]
 assert len(half)==180
 d0=min(sign*float(i['y0' if sign==1 else 'y1']) for i in half)
 d1=min(sign*(np.array(json.load(open('E:/Paraxis/M4L_20261216/motors.json'))[i['key'][-2:]])@[0,-41.1,0,1])[1]-6 for i in rd('massMW') if i['key'].startswith('seat'+side))
 assert d0>.799 and d1>1.899
 for b in [110,170]:
  for i in a:
   if not(i['id'].startswith(side) and int(i['deg'])==b):continue
   sep=max(float(i['n0'])-83,61-float(i['n1']),float(i['t0'])-13,-13-float(i['t1']))
   assert sep>4.80
   mov.append(dict(key=i['id'],beam=b,xz_sep=sep,offset_lower=sep-.060))
 stats.append(dict(side=side,host=d0,ear=d1,opposing_clip=7.9-3.5,stroke=255,endClear=255+d0-254,strokeSeatClear=255+d1-254))
wr('slide',mov);wr('split2',stats)
print(stats,min(i['xz_sep']for i in mov))
print('offset tolerance',.06*np.cos(np.pi/6),.15-.06*.5)
print('angled cross ear',min(float(i['gap'])for i in rd('module/guide')if i['ear']!=i['b']))
print('cross heel gap',61-(61*.5+16.15*np.sqrt(.75)))
print('tool conflicts',[(key,min(float(i['d'])for i in rd('clear')if i['check'].startswith(key)and not i['k'].startswith('seat')))for key in ['clip','pull']])

