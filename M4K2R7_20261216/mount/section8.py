from p8 import *
for r,R,y in [(2.9,4,-4.5),(2.9,4.4,-4.5),(2.9,4.4,-9),(2.9,4,-10.5),(2.9,3.2,-32.1),(2.9,3.4,-32.1),(3.24,4,-32.1),(3.44,4,-32.1)]:
 A=pi*(R*R-r*r);I=pi/4*(R**4-r**4)
 print(r,R,y,A,I,I/R,'V only',[(33+y)*Q*R/I for Q in (52.46,139.695)])
for f in ('P8','P8B','P8C'):
 try:
  z=readcsv(f+'.csv')
  print(f,sum(float(q['grams']) for q in z))
 except FileNotFoundError:pass

