import numpy as np
stations=[-111.1,-138.9,-7.9,-242.1,138.9,111.1,242.1,7.9]
lands=sorted([(v-8,v+8)for v in stations]+[(v-6,v+6)for v in (-88,88)])
# terminal flats, no abrupt end cut
zones=[]
for a,b in lands:
 if zones and a-zones[-1][1]<8:zones[-1]=(zones[-1][0],b)
 else:zones.append((a,b))
zones[0]=(-254,zones[0][1]);zones[-1]=(zones[-1][0],254)
def depth(y):
 z=min(max(a-y,y-b,0)for a,b in zones)
 u=min(z/4,1)
 return .7*u**3*(10-15*u+6*u*u)
def breaks(n):
 return np.unique(np.round([0,*stations,*[a for r in zones for a in r],*[x for i in range(len(zones)-1) for k in range(1,n+1) for x in (zones[i][1]+4*k/n,zones[i+1][0]-4*k/n)]],6))
if __name__=='__main__':print(zones,breaks(2))
