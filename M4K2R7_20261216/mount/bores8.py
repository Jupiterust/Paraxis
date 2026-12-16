from p8 import *
s=get('P8C.step')[0]
for y in (-4.6,-4.45,-4.2,-4,-3.9,-3,-2.2,-2.15,-2.09,-1.1):
 c=bolt(3.6,P,y,y+.01)
 print(y,2*math.sqrt(max(0,3.6**2-V(share(s,c))/.01/pi)))
