from body3 import *
lands=sorted([(v-8,v+8)for v in stations]+[(v-6,v+6)for v in (-88,88)])
def beam(b):
 a=g.cut(box(b,61,-254,-13,22,508,26),box(b,61.8,-255,-11.5,20.4,510,23))
 prev=-255
 for lo,hi in lands+[(255,256)]:
  if lo>prev:
   for z in [-13.3,12.3]:a=g.cut(a,box(b,60,prev,z,24,lo-prev,1.))
  prev=max(prev,hi)
 for y in stations:
  for x in rads:a=g.cut(a,disk(b,x,y,-14,28,3.01))
 return simple(a)
if __name__=='__main__':
 d=reload('S')
 d={k:v for k,v in d.items() if not k.startswith('liner')}
 for b in angles:
  d['rail%d'%b]=beam(b)
  for k,y in zip(A,stations):
   if not strong(k[-1],b):
    d.update({key:q for key,q in station(b,k,y,1.5).items()if key.startswith('sleeve')})
 out10('massI.csv',table(d));verify(d,'I')
 d.update(create());d.update(rack());verify(d,'I_E0')
