from integrate import *
def rib(j,i):
 s=mkMaster(j,i);F=flat(j)
 thick,width,z= (9,22,56) if j=='C' else (8,20,67)
 a=g.block(20,z,-width/2,29,thick,width)
 return g.union(s,g.tx(a,F))
if __name__=='__main__':
 s=allparts();old={k:v for k,v in s.items() if k[0]=='B'}
 for k in old:s[k]=rib(k[1],int(k[2]))
 print('delta',[g.mass(s[k])*.0027-g.mass(old[k])*.0027 for k in old])
 a=assemble(s);output({k:v for k,v in a.items() if k[0]!='M'},'K03R_structure')
 scan('rib',{k:v for k,v in s.items() if k[0] in 'AB'})
 b=list(g.walk(g.read("K03R_structure.step"),g.TopAbs_SOLID));a={k:(a[k] if k[0]=='M' else b.pop(0)) for k in a}
 import integrate;integrate.save=lambda f,r:save('R_'+f,r);pairs(a)


